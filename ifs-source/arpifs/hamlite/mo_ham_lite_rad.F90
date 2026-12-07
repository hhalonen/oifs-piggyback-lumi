! 
! based on mo_ham_rad.f90 
! in https://git.iac.ethz.ch/hammoz/icon-hammoz.git (hammoz/gpu/master)
!
! Philipp Weiss, University of Oxford  
!
! ICON
!
! ---------------------------------------------------------------
! Copyright (C) 2004-2024, DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! Contact information: icon-model.org
!
! See AUTHORS.TXT for a list of authors
! See LICENSES/ for license information
! SPDX-License-Identifier: BSD-3-Clause
! ---------------------------------------------------------------
 
MODULE mo_ham_lite_rad

  USE mo_kind_lite,                ONLY: dp
  USE mo_math_constants_lite,      ONLY: pi
  USE mo_subm_spec_lite,           ONLY: speclist 
  USE mo_ham_lite_main,            ONLY: nraddiag, nrad, &
                                    sizeclass, nclass 
  USE mo_ham_lite_spec,            ONLY: id_wat   
  USE mo_ham_lite_rad_data,        ONLY: Nwv_sw, Nwv_sw_opt, Nwv_lw,     &
                                    Nwv_tot, Nwv_sw_tot,            &
                                    cnr, cni,                       &
                                    log_x0_min, log_x0_max,         &
                                    log_ni_min,                     &
                                    x0_min, x0_max,                 &
                                    nnrmax, nnimax, ndismax,        &
                                    nr_min, nr_max, ni_min, ni_max, &
                                    inc_nr, inc_ni,                 &
                                    lambda, lambda_sw_opt,          &
                                    ham_lite_rad_data_init

  IMPLICIT NONE
  PRIVATE

  !--------------------
  ! module interface
  !--------------------

  PUBLIC :: ham_lite_rad_init,          & 
            ham_lite_rad_calc,          &  
            ham_lite_rad,               & 
!            ham_lite_rad_diag,          &  
            ham_lite_rad_gp2g,          &
            ham_lite_rad_check 
  

  !--------------------
  ! module parameters
  !--------------------
 
  INTEGER, PARAMETER :: nbndlw = 16, nbndsw = 14

  ! wavenumber limits in RTE-RRTMG [cm-1]
  ! 
  ! shortwave bands will be rearranged from RRTMG to RRTMGP  
  ! by rearrange_bands2rrtmgp in rte_rrtmgp_interface

  REAL(dp), PARAMETER :: wavenum1_sw(nbndsw) = (/ & ! lower wavenumber limit
    2680._dp, 3250._dp, 4000._dp, 4650._dp, &
    5150._dp, 6150._dp, 7700._dp, 8050._dp, 12850._dp, &
    16000._dp, 22650._dp, 29000._dp, 38000._dp, 820._dp /) 
  REAL(dp), PARAMETER :: wavenum2_sw(nbndsw) = (/ & ! upper wavenumber limit
    3250._dp, 4000._dp, 4650._dp, 5150._dp, &
    6150._dp, 7700._dp, 8050._dp, 12850._dp, 16000._dp, &
    22650._dp, 29000._dp, 38000._dp, 50000._dp, 2680._dp /)

  REAL(dp), PARAMETER :: wavenum1_lw(nbndlw) = (/ & ! lower wavenumber limit
    10._dp, 250._dp, 500._dp, 630._dp, 700._dp, 820._dp, &
    980._dp, 1080._dp, 1180._dp, 1390._dp, 1480._dp, 1800._dp, &
    2080._dp, 2250._dp, 2390._dp, 2680._dp /)
  REAL(dp), PARAMETER :: wavenum2_lw(nbndlw) = (/ & ! upper wavenumber limit
    250._dp, 500._dp, 630._dp, 700._dp, 820._dp, 980._dp, &
    1080._dp, 1180._dp, 1390._dp, 1480._dp, 1800._dp, 2080._dp, &
    2250._dp, 2390._dp, 2680._dp, 3250._dp /)

  REAL(dp), PARAMETER :: z4piover3 = 4.0_dp*pi/3.0_dp
  REAL(dp), PARAMETER :: zeps = EPSILON(1.0_dp)

  REAL(dp), PARAMETER ::  lamdia_sw = 533.0E-9_dp, lamdia_lw = 9732.0E-9_dp

  
  !--------------------
  ! module variables
  !-------------------- 

  INTEGER :: idxdia_sw, idxdia_lw
  
  ! --- Memory layout optimization  
  ! * lite_* arrays reordered to (nclass, N_T, N_rh, Nwv) for better access pattern
  !   - Also allows for 4x less array writing in the hot loop
  ! * This breaks the conventional kproma pattern, which is used for vectorization optimization.
  !   - Does not matter because the loops do not vectorize well due to the random access pattern 
  !      caused by indexing arrays by values from the lookup tables

  REAL(dp), DIMENSION(:,:,:,:), ALLOCATABLE ::  lite_sw_sig, lite_sw_omg, lite_sw_asy  ! sigma, omega, asym (sw only)
  REAL(dp), DIMENSION(:,:,:,:), ALLOCATABLE ::  lite_lw_sig
  REAL(dp), DIMENSION(:,:,:), ALLOCATABLE ::    lut1_sigma, lut1_g, lut1_omega, lut1_pp180, &
                                                lut2_sigma, lut2_g, lut2_omega, lut2_pp180, &
                                                lut3_sigma, lut4_sigma
! ---------------
! TODO:
!  * What to do with the optional sw bands. They were only used in the diagnostics 
!     subroutine, which was commented out and is now removed.
!     - They have no effect now. Could be removed?
!----------------

CONTAINS

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_lite_rad_init 
 
!    USE mo_mpi_lite,             ONLY: p_io, p_pe, p_bcast, p_comm_work
    USE mo_exception_lite,       ONLY: finish, message, message_text 
    USE mo_util_netcdf77_lite,   ONLY: read_var_nf77_3d 
    USE mo_util_string_lite,     ONLY: separator 
    USE mo_ham_lite_main,        ONLY: nrad 

    IMPLICIT NONE

    INTEGER :: jwv, iwv, jt, ierr
    LOGICAL :: lexist
    CHARACTER(len=256) :: cfile
 
    CALL message('','')
    CALL message('',separator)
    CALL message('ham_rad_initialize','parameter settings for radiation scheme')
    CALL message('','')
 
    CALL ham_lite_rad_data_init
 
    !--- check number of refractive indices

    IF ( Nwv_sw /= nbndsw .OR. Nwv_lw /= nbndlw)  &
      CALL finish('ham_rad_initialize','inconsistent number of wavelengths')

    IF (ANY(nrad(:)==1)) THEN
       IF ( SIZE(cnr,1)<Nwv_sw+Nwv_sw_opt .OR. SIZE(cni,1)<Nwv_sw+Nwv_sw_opt) THEN
          CALL finish('ham_rad_initialize', 'insufficient number of refractive indices defined for nrad = 1')
       END IF
    END IF
    IF (ANY(nrad(:)==2)) THEN
       IF ( SIZE(cnr,1)<Nwv_lw .OR. SIZE(cni,1)<Nwv_lw) THEN
          CALL finish('ham_rad_initialize', 'insufficient number of refractive indices defined for nrad = 2')
       END IF
    END IF
    IF (ANY(nrad(:)==3)) THEN
       IF ( SIZE(cnr,1)<Nwv_sw+Nwv_sw_opt+Nwv_lw .OR. SIZE(cni,1)<Nwv_sw+Nwv_sw_opt+Nwv_lw) THEN
          CALL finish('ham_rad_initialize', 'insufficient number of refractive indices defined for nrad = 3')
       END IF
    END IF

    !--- allocate memory for lookup tables 

    CALL ham_rad_mem

    !--- read in lookup tables 
    IF (ANY(nrad(:)==1) .OR. ANY(nrad(:)==3)) THEN

!      IF (p_pe == p_io) THEN

        cfile = 'lut_optical_properties_M7.nc'

        CALL message('ham_rad_initialize', 'reading lookup table from ' // TRIM(ADJUSTL(cfile)))
        INQUIRE (file=cfile, exist=lexist)

        IF (lexist) THEN
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "sigma_1", lut1_sigma, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "sigma_2", lut2_sigma, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "omega_1", lut1_omega, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "omega_2", lut2_omega, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "asym_1",  lut1_g,     ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "asym_2",  lut2_g,     ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "pp180_1", lut1_pp180, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "pp180_2", lut2_pp180, ierr )
        ELSE
          CALL message('ham_rad_initialize','file ' // TRIM(ADJUSTL(cfile)) // ' not available')
        END IF

!      END IF

      !CALL p_bcast(lut1_sigma, p_io, p_comm_work)
      !CALL p_bcast(lut1_g    , p_io, p_comm_work)
      !CALL p_bcast(lut1_omega, p_io, p_comm_work)
      !CALL p_bcast(lut1_pp180, p_io, p_comm_work)
      !CALL p_bcast(lut2_sigma, p_io, p_comm_work)
      !CALL p_bcast(lut2_g    , p_io, p_comm_work)
      !CALL p_bcast(lut2_omega, p_io, p_comm_work)
      !CALL p_bcast(lut2_pp180, p_io, p_comm_work)

    END IF
 
    IF (ANY(nrad(:)==2) .OR. ANY(nrad(:)==3)) THEN

!      IF (p_pe == p_io) THEN

        cfile = 'lut_optical_properties_lw_M7.nc'

        CALL message('ham_rad_initialize', 'reading lookup table from ' // TRIM(ADJUSTL(cfile)))
        INQUIRE (file=cfile,exist=lexist)

        IF (lexist) THEN
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "sigma_1_lw", lut3_sigma, ierr )
          CALL read_var_nf77_3d ( cfile, "nr", "ni", "dis", "sigma_2_lw", lut4_sigma, ierr )
        ELSE
          CALL message('ham_rad_initialize','file '//TRIM(ADJUSTL(cfile))//' not available')
        END IF

!      END IF

      !CALL p_bcast(lut3_sigma,p_io, p_comm_work)
      !CALL p_bcast(lut4_sigma,p_io, p_comm_work)

    END IF

    idxdia_sw = 1
    idxdia_lw = 1

    !--- initialize SW bands

    IF (ANY(nrad==1) .OR. ANY(nrad==3)) THEN 

      !---  interpolate wavelengths [m] from RRTM-SW wavenumbers [cm-1] 
      !     (hardcoded to RRTM-SW wavenumber indices)

      CALL message('', '')
      CALL message('', 'shortwave     wavelengths [nm]     limits [cm-1]')

      DO jwv = 1,Nwv_sw 
        !--- mid-wavelength 
        lambda(jwv) = (1.0_dp/wavenum1_sw(jwv) + 1.0_dp/wavenum2_sw(jwv)) / 2._dp * 0.01_dp
        WRITE(message_text,'(i3.3,10x,f10.1,5x,f10.1,5x,f10.1)') &
          jwv, lambda(jwv)*1.E9_dp, wavenum1_sw(jwv), wavenum2_sw(jwv) 
        CALL message('', message_text)
        IF ((lamdia_sw >= 0.01_dp/wavenum2_sw(jwv)) .AND.  & 
          (lamdia_sw < 0.01_dp/wavenum1_sw(jwv))) idxdia_sw = jwv
      END DO

      !--- add optional SW wavelengths
      CALL message('', '')
      CALL message('', 'shortwave     wavelengths (optional) [nm]')

      DO jwv=1, Nwv_sw_opt
        iwv=Nwv_sw + jwv
        lambda(iwv) = lambda_sw_opt(jwv)
        WRITE(message_text,'(i3.3,10x,f10.1)') iwv, lambda(iwv)*1.E9_dp
        CALL message('', message_text)
      END DO

    END IF

    !--- initialize LW bands

    IF (ANY(nrad==2) .OR. ANY(nrad==3)) THEN

      !---  interpolate wavelengths [m] from RRTM-LW wavenumbers [cm-1]:

      CALL message('', '')
      CALL message('', 'longwave     wavelengths [nm]     limits [cm-1]')

      DO jwv=1, Nwv_lw
        iwv = Nwv_sw+Nwv_sw_opt+jwv
        !--- mid-wavelength    
        lambda(iwv) = (1.0_dp/wavenum1_lw(jwv) + 1.0_dp/wavenum2_lw(jwv)) / 2._dp * 0.01_dp
        WRITE(message_text,'(i3.3,10x,f10.1,5x,f10.1,5x,f10.1)') &
          iwv, lambda(iwv)*1.E9_dp, wavenum1_lw(jwv), wavenum2_lw(jwv)
        CALL message('', message_text)
        IF ((lamdia_lw >= 0.01_dp/wavenum2_lw(jwv)) .AND.  &
          (lamdia_lw < 0.01_dp/wavenum1_lw(jwv))) idxdia_lw = jwv
      END DO
    END IF

    CALL message('', '')
    CALL message('', 'wavelengths for diagnostics [nm]')
    WRITE(message_text,'(i3.3,5x,f10.1)') idxdia_sw, lamdia_sw*1.E9_dp
    CALL message('', message_text)
    WRITE(message_text,'(i3.3,5x,f10.1)') Nwv_sw+Nwv_sw_opt+idxdia_lw, lamdia_lw*1.E9_dp
    CALL message('', message_text)

  END SUBROUTINE ham_lite_rad_init

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_rad_mem
 
    USE mo_ham_lite_main,   ONLY: nrad

    IMPLICIT NONE

    IF (ANY(nrad(:)==1) .OR. ANY(nrad(:)==3))THEN

      ALLOCATE( lut1_sigma(0:Nnrmax(1), 0:Nnimax(1), 0:Ndismax(1)), &
                lut1_g    (0:Nnrmax(1), 0:Nnimax(1), 0:Ndismax(1)), &
                lut1_omega(0:Nnrmax(1), 0:Nnimax(1), 0:Ndismax(1)), &
                lut1_pp180(0:Nnrmax(1), 0:Nnimax(1), 0:Ndismax(1))  )

      ALLOCATE( lut2_sigma(0:Nnrmax(2), 0:Nnimax(2), 0:Ndismax(2)), &
                lut2_g    (0:Nnrmax(2), 0:Nnimax(2), 0:Ndismax(2)), &
                lut2_omega(0:Nnrmax(2), 0:Nnimax(2), 0:Ndismax(2)), &
                lut2_pp180(0:Nnrmax(2), 0:Nnimax(2), 0:Ndismax(2))  )

    END IF

    IF (ANY(nrad(:)==2) .OR. ANY(nrad(:)==3))THEN

      ALLOCATE( lut3_sigma(0:Nnrmax(3), 0:Nnimax(3), 0:Ndismax(3)), &
                lut4_sigma(0:Nnrmax(4), 0:Nnimax(4), 0:Ndismax(4))  )

    END IF

  END SUBROUTINE ham_rad_mem

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_lite_rad_calc
  
!    USE mo_mpi_lite,               ONLY: p_pe, p_io
    USE mo_exception_lite,         ONLY: finish   
    USE mo_ham_lite_main,          ONLY: nrad, sigma_fine, sigma_coarse, sigma_mode  
    USE mo_ham_lite_misc,          ONLY: lite_rwet
    USE mo_ham_lite_kappa,         ONLY: N_T,N_rh  

    IMPLICIT NONE
  
    INTEGER :: jtm, jrh, jclass, itable, &  
               jwv, jlwv ! RRTM SW and LW band numbers 
    REAL(dp) :: rdry, rwet, & ! dry and wet radii [m]
                znr, zni,   & ! real and imaginary part of refractive index
                zxx           ! size parameter  
    REAL(dp) :: zsigma, zomega, zasym            

    IF (.NOT. ALLOCATED(lite_sw_sig)) ALLOCATE(lite_sw_sig(nclass,N_T,N_rh,Nwv_sw_tot))
    IF (.NOT. ALLOCATED(lite_sw_omg)) ALLOCATE(lite_sw_omg(nclass,N_T,N_rh,Nwv_sw_tot))
    IF (.NOT. ALLOCATED(lite_sw_asy)) ALLOCATE(lite_sw_asy(nclass,N_T,N_rh,Nwv_sw_tot))
    IF (.NOT. ALLOCATED(lite_lw_sig))  ALLOCATE(lite_lw_sig(nclass,N_T,N_rh,Nwv_lw))
   
    DO jwv = 1,Nwv_lw
      DO jrh = 1,N_rh
        DO jtm = 1,N_T
          DO jclass = 1, nclass
            lite_lw_sig(jclass,jtm,jrh,jwv) = 0._dp 
          END DO
        END DO
      END DO
    END DO

    DO jwv = 1,Nwv_sw_tot
      DO jrh = 1,N_rh
        DO jtm = 1,N_T
          DO jclass = 1, nclass
            lite_sw_sig(jclass,jtm,jrh,jwv) = 0._dp
            lite_sw_omg(jclass,jtm,jrh,jwv) = 0._dp
            lite_sw_asy(jclass,jtm,jrh,jwv) = 0._dp
          END DO
        END DO
      END DO
    END DO
 
    !--- 1) calculate optical properties for SW bands:
      
    IF (ANY(nrad(:)==1) .OR. ANY(nrad(:)==3)) THEN

      DO jclass = 1,nclass
        IF (nrad(jclass)==1 .OR. nrad(jclass)==3) THEN

          DO jwv = 1,Nwv_sw+Nwv_sw_opt
          
            ! loop over relative humidity and temperature 
            DO jrh = 1,N_rh
              DO jtm = 1,N_T
              
                ! get dry and wet radii [m]
                rdry = sizeclass(jclass)%lite_radi  
                rwet = lite_rwet(jtm,jrh,jclass)  

                !--- 1.1) calculate volume averaged refractive index nr and ni:
                CALL ham_rad_refrac( jclass, jwv, rdry, rwet, znr,  zni )
  
                !--- 1.2) calculate size parameter:
                zxx = 2.0_dp * pi * rwet / lambda(jwv)

                !--- 1.3) call look up table for optical properties:
                IF (ABS(sigma_mode(jclass) - sigma_fine) < zeps) THEN
                  itable=1
                ELSE IF  ((ABS(sigma_mode(jclass) - sigma_coarse) < zeps)) THEN
                  itable=2
                ELSE 
                  CALL finish('ham_rad','incompatible standard deviation in modal setup')
                END IF
   
                IF (itable == 1) THEN
                  CALL ham_rad_fitplus( zxx, znr, zni, itable,  &
                                        lut1_sigma, zsigma,     & 
                                        lut1_omega, zomega,     &
                                        lut1_g, zasym           )
                ELSE 
                  CALL ham_rad_fitplus( zxx, znr, zni, itable,  &
                                        lut2_sigma, zsigma,     &
                                        lut2_omega, zomega,     &
                                        lut2_g, zasym           )
                END IF
  
                lite_sw_sig(jclass,jtm,jrh,jwv) = zsigma 
                lite_sw_omg(jclass,jtm,jrh,jwv) = zomega 
                lite_sw_asy(jclass,jtm,jrh,jwv) = zasym

                lite_sw_sig(jclass,jtm,jrh,jwv) = lite_sw_sig(jclass,jtm,jrh,jwv)*lambda(jwv)*lambda(jwv)
             
              END DO ! jtm
            END DO ! jrh

          END DO ! jwv
 
        END IF ! nrad
      END DO ! jclass

    END IF  

    !--- 2) calculate optical properties for LW bands:

    IF (ANY(nrad(:)==2) .OR. ANY(nrad(:)==3)) THEN

      DO jclass = 1,nclass
        IF (nrad(jclass)==2 .OR. nrad(jclass)==3) THEN

          DO jwv = 1,Nwv_lw

            jlwv = Nwv_sw+Nwv_sw_opt+jwv ! total SW + LW wavelengths  

            ! loop over relative humidity and temperature 
            DO jrh = 1,N_rh
              DO jtm = 1,N_T

                ! get dry and wet radii [m]
                rdry = sizeclass(jclass)%lite_radi   
                rwet = lite_rwet(jtm,jrh,jclass)  

                !--- 2.1) calculate volume averaged refractive index nr and ni:
                CALL ham_rad_refrac( jclass, jlwv, rdry, rwet, znr,  zni )
  
                !--- 2.2) calculate size parameter:
                zxx = 2.0_dp * pi * rwet / lambda(jlwv)

                !--- 2.3) Call look up table for optical properties:

                IF (ABS(sigma_mode(jclass) - sigma_fine) < zeps) THEN
                  itable=3
                ELSE IF ((ABS(sigma_mode(jclass) - sigma_coarse) < zeps)) THEN
                  itable=4
                ELSE 
                  CALL finish('ham_rad','incompatible standard deviation in modal setup')
                END IF
       
                IF (itable == 3) THEN
                  CALL ham_rad_fitplus( zxx, znr, zni,              &
                                        itable, lut3_sigma, zsigma  )
                ELSE
                  CALL ham_rad_fitplus( zxx, znr, zni,              &
                                        itable, lut4_sigma, zsigma  )
                END IF
  
                lite_lw_sig(jclass,jtm,jrh,jwv) = zsigma
        
                lite_lw_sig(jclass,jtm,jrh,jwv) = lite_lw_sig(jclass,jtm,jrh,jwv)*lambda(jlwv)*lambda(jlwv)

              END DO ! jtm
            END DO ! jrh
              
          END DO !jlwv
 
        END IF !nrad
      END DO !nclass

    END IF

  END SUBROUTINE ham_lite_rad_calc

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_rad_refrac( kmod, kwv, rdry, rwet, pnr, pni )
 
    USE mo_ham_lite_main,   ONLY: cmr2ram 

    IMPLICIT NONE
 
    INTEGER,  INTENT(IN)  :: kmod ! current mode
    INTEGER,  INTENT(IN)  :: kwv  ! current wavelength 
    REAL(dp), INTENT(IN)  :: rdry, rwet  ! dry and wet radius [m]
    REAL(dp), INTENT(OUT) :: pnr, pni ! real and imaginary parts of refractive index
 
    INTEGER :: jspec, ispec, nspec, ikey 
    REAL(dp) :: vdry, vwet, zv, zvsum, znrsum, znisum 

    zvsum = 0._dp 
    znrsum = 0._dp
    znisum = 0._dp

    vdry = z4piover3 * (cmr2ram(kmod) * rdry)**3.0_dp
    vwet = z4piover3 * (cmr2ram(kmod) * rwet)**3.0_dp

    IF (nrad(kmod) > 0) THEN

      ! add aerosol compounds
      nspec = sizeclass(kmod)%lite_nspe
      DO jspec = 1,nspec

          zv = sizeclass(kmod)%lite_vspe(jspec) * vdry
          
          ispec = sizeclass(kmod)%lite_ispe(jspec)
          ikey = speclist(ispec)%iaerorad

          znrsum = znrsum + cnr(kwv,ikey) * zv
          znisum = znisum + cni(kwv,ikey) * zv
          zvsum = zvsum + zv

      END DO

      ! add aerosol water
      IF (sizeclass(kmod)%lsoluble) THEN
              
        zv = vwet - vdry

        ikey = speclist(id_wat)%iaerorad

        znrsum = znrsum + cnr(kwv,ikey) * zv
        znisum = znisum + cni(kwv,ikey) * zv
        zvsum = zvsum + zv
    
      END IF

    END IF
 
    ! compute volume weighted average
    pnr = znrsum / zvsum 
    pni = znisum / zvsum 

  END SUBROUTINE ham_rad_refrac

!---------------------------------------------------------------------------------------------------
  
  SUBROUTINE ham_rad_fitplus( pxx, pnr, pni, ktable, plut1, pfit1, plut2, pfit2, plut3, pfit3  )
    
    IMPLICIT NONE
 
    INTEGER,  INTENT(IN)  :: ktable 
    REAL(dp), INTENT(IN)  :: pnr, pni, pxx
    REAL(dp), INTENT(IN)  :: plut1(0:Nnrmax(ktable), 0:Nnimax(ktable), 0:Ndismax(ktable))
    REAL(dp), INTENT(IN), OPTIONAL  :: plut2(0:Nnrmax(ktable), 0:Nnimax(ktable), 0:Ndismax(ktable))
    REAL(dp), INTENT(IN), OPTIONAL  :: plut3(0:Nnrmax(ktable), 0:Nnimax(ktable), 0:Ndismax(ktable))
    REAL(dp), INTENT(OUT) :: pfit1
    REAL(dp), INTENT(OUT), OPTIONAL :: pfit2
    REAL(dp), INTENT(OUT), OPTIONAL :: pfit3
  
    INTEGER :: Ndis, Nnr, Nni   
 
    IF (  (pxx >= x0_min(ktable)) .AND. (pxx <= x0_max(ktable)) .AND. &
          (pnr >= nr_min(ktable)) .AND. (pnr <= nr_max(ktable)) .AND. &
          (pni >= ni_min(ktable)) .AND. (pni <= ni_max(ktable))       ) THEN

      Ndis = NINT((LOG(pxx) - log_x0_min(ktable)) / (log_x0_max(ktable) - log_x0_min(ktable)) * REAL(Ndismax(ktable),dp))
      Ndis = MIN(Ndismax(ktable) - 1, MAX(0,Ndis))

      Nnr = NINT((pnr - nr_min(ktable)) / inc_nr(ktable))
      Nnr = MIN(Nnrmax(ktable) - 1, MAX(0,Nnr))

      Nni = NINT((LOG(pni) - log_ni_min(ktable)) / inc_ni(ktable))
      Nni = MIN(Nnimax(ktable) - 1, MAX(0,Nni))

      pfit1 = plut1(Nnr,Nni,Ndis)
                
      IF (PRESENT(plut2)) pfit2 = plut2(Nnr,Nni,Ndis)
      IF (PRESENT(plut3)) pfit3 = plut3(Nnr,Nni,Ndis)

    ELSE
                
      pfit1 = 0._dp

      IF (PRESENT(plut2)) pfit2 = 0._dp
      IF (PRESENT(plut3)) pfit3 = 0._dp

    END IF
 
  END SUBROUTINE ham_rad_fitplus

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_lite_rad ( jg, jb, jcs, jce, kproma, klev, ktrac, kbndlw, kbndsw,      &
                            pxm_trc, tk_fl, pp_fl, sh_fl,                               &
                            aer_tau_sw_vr, aer_ssa_sw_vr, aer_asy_sw_vr, aer_tau_lw_vr  )
  
    USE mo_ham_lite_main,     ONLY: nrad   
    USE mo_ham_lite_misc,     ONLY: lcheck_rad, ham_lite_relhum, ham_lite_rindex, &
                                    lite_rwet, ham_lite_check_i2d, ham_lite_check_r2d 

    IMPLICIT NONE

    !--- Arguments
    INTEGER, INTENT(IN) :: jg, jb, jcs, jce, kproma, klev, ktrac, kbndlw, kbndsw
    REAL(dp), INTENT(IN)  ::  pxm_trc(kproma,klev,ktrac), & ! number [#/m2]
                              tk_fl(kproma,klev),         & ! temperature at full levels [K]
                              pp_fl(kproma,klev),         & ! pressure at full levels [Pa]
                              sh_fl(kproma,klev)            ! specific humidity at full levels [kg/kg]
    REAL(dp), INTENT(INOUT) ::  aer_tau_sw_vr(kproma,klev,kbndsw),  & ! SW aerosol optical depth
                                aer_ssa_sw_vr(kproma,klev,kbndsw),  & ! SW aerosol single scattering albedo
                                aer_asy_sw_vr(kproma,klev,kbndsw),  & ! SW aerosol asymmetry factor
                                aer_tau_lw_vr(kproma,klev,kbndlw)     ! LW aerosol optical depth 

    !--- Local variables 
    INTEGER  :: jclass, jl, jk, jwv, jlwv              ! loop indices
    INTEGER  :: itrac, ikl, itp, irh                   ! derived indices
    INTEGER  :: ix_tp(kproma, klev), &                 ! temperature lookup table index
                ix_rh(kproma,klev)                     ! relative-humidity LUT index
    LOGICAL  :: lsw_class(nclass), llw_class(nclass)   ! per-class sw/lw activity flags
    REAL(dp) :: msw_class(nclass), mlw_class(nclass)   ! real-valued sw/lw activity mask (1.0/0.0)
    REAL(dp) :: ztau, zta_om, zta_om_as                ! SW intermed results: tau, tau*omega, tau*omega*asym 
    REAL(dp) :: zdtau, zdta_om                         ! per-class intermediates to ztau, zta_om 
    REAL(dp) :: rh_fl(kproma,klev)                     ! relative humidity at full levels [kg/kg]
    REAL(dp) :: znum(nclass,kproma,klev)               ! tracer number [#/m2]
    
    
    CALL ham_lite_relhum  ( jcs, jce, kproma, klev, sh_fl, tk_fl, pp_fl, rh_fl ) 
    CALL ham_lite_rindex  ( jcs, jce, kproma, klev, tk_fl, rh_fl, ix_tp, ix_rh )
 
    IF (lcheck_rad) THEN
      CALL ham_lite_check_r2d( jb, jcs, jce, 1, klev, kproma, sh_fl, 'ham_lite_rad', 'sh_fl' )
      CALL ham_lite_check_r2d( jb, jcs, jce, 1, klev, kproma, tk_fl, 'ham_lite_rad', 'tk_fl' )
      CALL ham_lite_check_r2d( jb, jcs, jce, 1, klev, kproma, pp_fl, 'ham_lite_rad', 'pp_fl' )
      CALL ham_lite_check_r2d( jb, jcs, jce, 1, klev, kproma, rh_fl, 'ham_lite_rad', 'rh_fl' )
      CALL ham_lite_check_i2d( jb, jcs, jce, 1, klev, kproma, ix_tp, 'ham_lite_rad', 'ix_tp' )
      CALL ham_lite_check_i2d( jb, jcs, jce, 1, klev, kproma, ix_rh, 'ham_lite_rad', 'ix_rh' )
    END IF
    
    !--- Per-class activity flags
    ! nrad(aerosol_class): 0=inactive, 1=sw only, 2=lw only, 3=sw and lw
    DO jclass = 1,nclass
      lsw_class(jclass) = (nrad(jclass)==1 .OR. nrad(jclass)==3)
      llw_class(jclass) = (nrad(jclass)==2 .OR. nrad(jclass)==3)
      msw_class(jclass) = MERGE(1.0_dp, 0.0_dp, lsw_class(jclass))  ! These masks are used to avoid       
      mlw_class(jclass) = MERGE(1.0_dp, 0.0_dp, llw_class(jclass))  ! branching in the innermost loop
    END DO
   
    znum_loop: DO jclass = 1, nclass
      itrac = sizeclass(jclass)%idt_no
      DO jk = 1,klev
        DO jl = jcs,jce
          znum(jclass,jl,jk) = pxm_trc(jl,jk,itrac)  
        END DO 
      END DO
    END DO znum_loop


    IF (ANY(lsw_class)) THEN
      lsw_calc_loop: DO jwv = 1,Nwv_sw
        DO jk = 1,klev
          ikl = jk    ! OIFS: no vertical flip (IFS levels already top-down); box used klev+1-jk
          DO jl = jcs,jce
            itp  = ix_tp(jl,ikl)
            irh  = ix_rh(jl,ikl)
            ztau = 0._dp
            zta_om  = 0._dp
            zta_om_as = 0._dp
            DO jclass = 1,nclass
              ! Branch-free: msw_class(jclass) is 1.0 for active sw classes, 0.0
              ! otherwise, computed once outside the hot loops.
              zdtau     = znum(jclass,jl,ikl) * lite_sw_sig(jclass,itp,irh,jwv) * msw_class(jclass)
              zdta_om   = zdtau * lite_sw_omg(jclass,itp,irh,jwv)
              ztau      = ztau + zdtau
              zta_om    = zta_om  + zdta_om
              zta_om_as = zta_om_as + zdta_om * lite_sw_asy(jclass,itp,irh,jwv)
            END DO
            aer_tau_sw_vr(jl,jk,jwv) = aer_tau_sw_vr(jl,jk,jwv) + ztau
            aer_ssa_sw_vr(jl,jk,jwv) = aer_ssa_sw_vr(jl,jk,jwv) + zta_om
            aer_asy_sw_vr(jl,jk,jwv) = aer_asy_sw_vr(jl,jk,jwv) + zta_om_as
          END DO
        END DO
      END DO lsw_calc_loop
    END IF
 
    IF (ANY(llw_class)) THEN
      llw_calc_loop: DO jwv = 1,Nwv_lw
        DO jk = 1,klev
          ikl = jk    ! OIFS: no vertical flip (IFS levels already top-down); box used klev+1-jk
          DO jl = jcs,jce
            itp  = ix_tp(jl,ikl)
            irh  = ix_rh(jl,ikl)
            ztau = 0._dp
            DO jclass = 1,nclass
              ! Branch-free: mlw_class(jclass) is 1.0 for active lw classes, 0.0
              ! otherwise, computed once outside the hot loops.
              ztau = ztau + znum(jclass,jl,ikl) * lite_lw_sig(jclass,itp,irh,jwv) * mlw_class(jclass)
            END DO
            aer_tau_lw_vr(jl,jk,jwv) = aer_tau_lw_vr(jl,jk,jwv) + ztau
          END DO
        END DO
      END DO llw_calc_loop
    END IF
   
    ! Loops below this point could be fused with the earlier ones for small performance gain 
    ! The cost on the understandability of the code is too high
    
    !--- calculate weighted properties
    !  * It seems weird that accumulated inout variables are normalized like this
    !  * Works because they are filled with zeros on every timestep by the interface routine
    !     before this routine is called.
    sw_norm_loop: DO jwv = 1,Nwv_sw
      DO jk = 1,klev
        DO jl = jcs,jce
          IF (aer_ssa_sw_vr(jl,jk,jwv) > zeps) THEN
            aer_asy_sw_vr(jl,jk,jwv) = aer_asy_sw_vr(jl,jk,jwv) / aer_ssa_sw_vr(jl,jk,jwv)
          ELSE
            aer_asy_sw_vr(jl,jk,jwv) = 0.0_dp
          END IF
          IF (aer_tau_sw_vr(jl,jk,jwv) > zeps) THEN
            aer_ssa_sw_vr(jl,jk,jwv) = aer_ssa_sw_vr(jl,jk,jwv) / aer_tau_sw_vr(jl,jk,jwv)
          ELSE
            aer_ssa_sw_vr(jl,jk,jwv) = 1.0_dp
          END IF
        END DO
      END DO
    END DO sw_norm_loop

    !--- remove negatives ---
    lw_zero_loop: DO jwv = 1,kbndlw
      DO jk = 1,klev
        DO jl = jcs,jce
          aer_tau_lw_vr(jl,jk,jwv) = MAX( aer_tau_lw_vr(jl,jk,jwv), 0.0_dp )
        END DO
      END DO
    END DO lw_zero_loop
    
    sw_zero_loop: DO jwv = 1,kbndsw
      DO jk = 1,klev
        DO jl = jcs,jce
          aer_tau_sw_vr(jl,jk,jwv)  = MAX( aer_tau_sw_vr(jl,jk,jwv), 0.0_dp )
          aer_ssa_sw_vr(jl,jk,jwv)  = MAX( aer_ssa_sw_vr(jl,jk,jwv), 0.0_dp )
          aer_asy_sw_vr(jl,jk,jwv)  = MAX( aer_asy_sw_vr(jl,jk,jwv), 0.0_dp )
        END DO
      END DO
    END DO sw_zero_loop
    
  END SUBROUTINE ham_lite_rad

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_lite_rad_gp2g( kbndlw, kbndsw, kband_lw, kband_sw, zband_lw, zband_sw )
 
    IMPLICIT NONE

    INTEGER, INTENT(IN) ::  kbndlw, & ! number of LW bands
                            kbndsw    ! number of SW bands  
    REAL(dp), INTENT(IN)::  kband_lw (2,kbndlw),  &   ! limits of longwave bands [1/cm] - RRTMGP 
                            kband_sw (2,kbndsw)       ! limits of shortwave bands [1/cm] - RRTMGP
    REAL(dp), INTENT(INOUT):: zband_lw (2,kbndlw),  &   ! limits of longwave bands [1/cm] - RRTMG
                              zband_sw (2,kbndsw)       ! limits of shortwave bands [1/cm] - RRTMG

    INTEGER :: jk, jl 

    DO jl = 1,2
      
      DO jk = 1,kbndlw-1
        zband_lw(jl,jk) = kband_lw(jl,jk+1) 
      END DO 
      zband_lw(jl,kbndlw) = kband_lw(jl,1)  

      DO jk = 1,kbndsw-1
        zband_sw(jl,jk) = kband_sw(jl,jk+1) 
      END DO 
      zband_sw(jl,kbndsw) = kband_sw(jl,1)  
      
    END DO

  END SUBROUTINE ham_lite_rad_gp2g

!---------------------------------------------------------------------------------------------------

  SUBROUTINE ham_lite_rad_check(  jb, jcs, jce, kproma, klev, kbndlw, kbndsw,                 &
                                  zband_lw, zband_sw,                                         &
                                  aer_tau_sw_vr, aer_ssa_sw_vr, aer_asy_sw_vr, aer_tau_lw_vr  )

!    USE mo_mpi_lite,             ONLY: p_pe, p_io
    USE mo_ham_lite_misc,        ONLY: ham_lite_stat_r2d

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: jb, jcs, jce, kproma, klev, kbndlw, kbndsw
    REAL(dp), INTENT(IN)::  zband_lw(2,kbndlw), zband_sw(2,kbndsw)       
    REAL(dp), INTENT(IN) :: aer_tau_sw_vr(kproma,klev,kbndsw),   &  
                            aer_ssa_sw_vr(kproma,klev,kbndsw),   &  
                            aer_asy_sw_vr(kproma,klev,kbndsw),   &  
                            aer_tau_lw_vr(kproma,klev,kbndlw)       

    INTEGER :: jwv
    REAL(dp)  :: zmin, zmax, zmean
  
!    IF ((p_pe == p_io) .AND. (jb == 1)) THEN 

      write(*,*) 'shortwave band' 
      DO jwv = 1,kbndsw
        write(*,'(a,5x,i3,5x,e10.3,5x,e10.3)') 'sw', jwv, zband_sw(1,jwv), zband_sw(2,jwv) 
        CALL ham_lite_stat_r2d( jcs, jce, 1, klev, kproma, aer_tau_sw_vr(:,:,jwv), zmin, zmax, zmean ) 
        write(*,'(a,5x,e12.4,5x,e12.4,5x,e12.4)') 'aer_tau_sw_vr (min, max, mean)', zmin, zmax, zmean 
        CALL ham_lite_stat_r2d( jcs, jce, 1, klev, kproma, aer_ssa_sw_vr(:,:,jwv), zmin, zmax, zmean ) 
        write(*,'(a,5x,e12.4,5x,e12.4,5x,e12.4)') 'aer_ssa_sw_vr (min, max, mean)', zmin, zmax, zmean    
        CALL ham_lite_stat_r2d( jcs, jce, 1, klev, kproma, aer_asy_sw_vr(:,:,jwv), zmin, zmax, zmean ) 
        write(*,'(a,5x,e12.4,5x,e12.4,5x,e12.4)') 'aer_asy_sw_vr (min, max, mean)', zmin, zmax, zmean
      END DO 

      write(*,*) 'longwave band' 
      DO jwv = 1,kbndlw
        write(*,'(a,5x,i3,5x,e10.3,5x,e10.3)') 'lw', jwv, zband_lw(1,jwv), zband_lw(2,jwv) 
        CALL ham_lite_stat_r2d( jcs, jce, 1, klev, kproma, aer_tau_lw_vr(:,:,jwv), zmin, zmax, zmean ) 
        write(*,'(a,5x,e12.4,5x,e12.4,5x,e12.4)') 'aer_tau_lw_vr (min, max, mean)', zmin, zmax, zmean
      END DO 

!    END IF 

  END SUBROUTINE ham_lite_rad_check
 
END MODULE mo_ham_lite_rad
