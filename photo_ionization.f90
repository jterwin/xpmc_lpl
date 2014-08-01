MODULE photo_ionization

  USE domus, ONLY: nr, ntheta, nphi

  IMPLICIT NONE

  !
  INTEGER :: npoints_solar
  DOUBLE PRECISION, ALLOCATABLE :: lam_solar(:), flux_solar(:), sigma_solar(:)

  !
  DOUBLE PRECISION :: flux_avg(nr,ntheta,nphi), tau_avg(nr,ntheta,nphi)
  DOUBLE PRECISION :: t_ion(nr,ntheta,nphi), dP_ion(nr,ntheta,nphi)

  !
  DOUBLE PRECISION :: t_ion_thin, dP_ion_thin
  

CONTAINS


  SUBROUTINE init_ionization()

    USE constants_mks, ONLY: cs
    USE params, ONLY: F_ion, dt

    INTEGER :: n, io
    DOUBLE PRECISION :: lam1, lam2, flux, i

    DOUBLE PRECISION, PARAMETER :: lam_min = 0.0d0, lam_max = 95.0d0

    write(*,*) ""
    write(*,*) "here"

    OPEN(UNIT = 10, FILE = "./data/full_solar.dat", ACTION="READ", STATUS="OLD", IOSTAT =io)
    READ(10,*) ! skip 1st line
    
    ! count number of bins that will ionize
    n = 0
    DO 
       READ(10,*,IOSTAT = io) lam1, lam2, flux, i
       !WRITE(*,*) lam1, lam2, flux, i
       IF (io .gt. 0) THEN
          WRITE(*,*) "photo_ionization: something went wrong in reading full_solar.dat"
          STOP
       ELSEIF (io .lt. 0) THEN
          !WRITE(*,*) "photo_ionization: EOF1"
          EXIT
       ELSE
          IF (lam2 .ge. lam_min .AND. lam1 .le. lam_max) THEN
             n = n + 1
          ENDIF
       ENDIF
    ENDDO
    npoints_solar = n
    ALLOCATE(lam_solar(npoints_solar), flux_solar(npoints_solar), sigma_solar(npoints_solar))

    ! read in wavenumber and flux
    REWIND(10)
    READ(10,*)
    n = 0
    DO 
       READ(10,*,IOSTAT = io) lam1, lam2, flux, i
       !WRITE(*,*) lam1, lam2, flux, i
       IF (io .gt. 0) THEN
          WRITE(*,*) "photo_ionization: something went wrong in reading full_solar.dat"
          STOP
       ELSEIF (io .lt. 0) THEN
          WRITE(*,"(A,I3,A)") "photo_ionization: read in ", npoints_solar, &
               " points from full_solar.dat"
          EXIT
       ELSE
          IF (lam2 .ge. lam_min .AND. lam1 .le. lam_max) THEN
             n = n+1
             lam_solar(n) = 0.5d0*(lam1+lam2)
             flux_solar(n) = flux
             !sigma_solar(n) = h2_xsec(cs/lam_solar(n)*1.0d9)
             IF (lam1 .lt. 1.0d-4) THEN
                sigma_solar(n) = h2_xsec(cs/lam_solar(n)*1.0d9)
             ELSE
                sigma_solar(n) = 0.5d0*(h2_xsec(cs/lam1*1.0d9)+h2_xsec(cs/lam2*1.0d9))
             ENDIF
          ENDIF
       ENDIF
    ENDDO

    ! rescale from cgs to mks
    lam_solar = lam_solar * 1.0d-9    ! convert nm to m
    flux_solar = flux_solar * 1.0d4   ! convert cm^-2 to m^-2
    sigma_solar = sigma_solar * 1d-4  ! convert cm^2 to m^2

!!$   DO n = 1,npoints_solar
!!$      WRITE(*,'(F10.3,2ES10.3)') lam_solar(n)*1d9, flux_solar(n), sigma_solar(n)
!!$   ENDDO

   t_ion_thin = 1.0d0 / (F_ion*sum(flux_solar*sigma_solar))
   dP_ion_thin = 1.0d0 - exp(-dt/t_ion_thin)

   WRITE(*,*) ""
   WRITE(*,'(A30,ES12.4)') "average ionization cross section", sum(sigma_solar)/npoints_solar
   WRITE(*,'(A30,ES12.4)') "avearage photon flux", sum(flux_solar)
   WRITE(*,'(A30,ES12.4)') "t_ion_thin (at 1 Au)", t_ion_thin
   WRITE(*,'(A30,ES12.4)') "dP_ion_thin", dp_ion_thin
   WRITE(*,*) ""


  END SUBROUTINE init_ionization



  ! H ionization cross section from Hummer and Seaton 1963
  FUNCTION h2_xsec(x)

    USE constants_mks, ONLY: pi, hplnk, eV, E0

    DOUBLE PRECISION :: h2_xsec
    DOUBLE PRECISION, INTENT(IN) :: x

    DOUBLE PRECISION :: th, y, yt, e1, e2, fy

    th = E0*eV/hplnk
    IF (x .lt. th) THEN
       h2_xsec = 0.0d0

    ELSE
       y = x/th
       yt = y - 1.0d0
       e1 = -2.0d0*pi/sqrt(yt)
       e2 = 4.0d0 - 4.0d0/sqrt(yt)*atan(sqrt(yt))
       fy = y**(-4) * (1.0d0-exp(e1))**(-1) * exp(e2)

       h2_xsec = fy*6.3d-18

    ENDIF

    RETURN

  END FUNCTION h2_xsec



  FUNCTION is_ionized(x, r, rs)
    
    USE constants_mks, ONLY: AU
    USE params, ONLY: r0, rt, r_orbit, dt

    USE domus, ONLY: locate_cell_index

    LOGICAL :: is_ionized
    DOUBLE PRECISION, INTENT(IN) :: x(3), r, rs
    
    INTEGER :: indr, indt, indp

    DOUBLE PRECISION :: t_ion, dp, ran
    
    IF (r .gt. r0 .and. r .lt. rt) THEN
       CALL locate_cell_index(x,r,indr,indt,indp)

       ! lookup tion *****NEED TO UPDATE******
       t_ion = t_ion_thin * (rs/AU)**2
       dp = 1-exp(-dt/t_ion)

    ELSE

       ! thin limit
       t_ion = t_ion_thin * (rs/AU)**2
       dp = 1-exp(-dt/t_ion)
       !write(*,*) rs/AU, dp


    ENDIF

    CALL random_number(ran)

    IF (ran .lt. dp) THEN
       is_ionized = .true.
    ELSE
       is_ionized = .false.
    ENDIF

    RETURN

  END FUNCTION is_ionized

END MODULE photo_ionization
