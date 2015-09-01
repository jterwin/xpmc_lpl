MODULE photo_ionization

  use constants, only: dp
  USE domus, ONLY: nr, ntheta, nphi
  IMPLICIT NONE

  !
  INTEGER :: npoints_solar
  DOUBLE PRECISION, ALLOCATABLE :: lam_solar(:), flux_solar(:), sigma_solar(:)

  !
  DOUBLE PRECISION :: flux_avg(nr,ntheta,nphi), col_avg(nr,ntheta,nphi)
  DOUBLE PRECISION :: t_ion_cell(nr,ntheta,nphi), dP_ion_cell(nr,ntheta,nphi)

  !
  DOUBLE PRECISION :: t_ion_thin, dP_ion_thin


CONTAINS


  !
  ! return logical true/false if particle is ionized this time step
  !
  FUNCTION is_ionized(x, r, rs)

    USE constants, ONLY: AU
    USE params, ONLY: r0, rt, r_orbit, dt

    USE domus, ONLY: locate_cell_index

    LOGICAL :: is_ionized
    DOUBLE PRECISION, INTENT(IN) :: x(3), r, rs

    INTEGER :: indr, indt, indp

    DOUBLE PRECISION :: t_ion, dp, ran

    IF (r .gt. r0 .and. r .lt. rt) THEN
       CALL locate_cell_index(x,r,indr,indt,indp)

       ! lookup tion *****NEED TO UPDATE******
       t_ion = t_ion_cell(indr,indt,indp)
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

  

  SUBROUTINE init_ionization()

    USE constants, ONLY: cs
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


  SUBROUTINE update_ionization()

    USE constants, ONLY: AU, cs
    USE params, ONLY: r_planet, r0, rt, r_orbit, F_ion, dt
    USE domus, ONLY: locate_cell_index, res_n
    use ExtFiles, only: UVstruct, ReadUVstruct

    INTEGER :: NNX = 1001, NNY = 1001, NNZ = 1001
    DOUBLE PRECISION :: delx, dely, delz, delA
    DOUBLE PRECISION :: xyz(3), r, xyzs(3), rs, colN

    DOUBLE PRECISION :: n1, n2, tinv
    INTEGER :: ix, iy, iz
    INTEGER :: indr, indt, indp

    INTEGER :: ir, ip, it

    INTEGER :: counts_avg(nr,ntheta,nphi)

    integer :: ilam
    type(uvstruct) :: solarvals
  
    call ReadUVstruct(solarvals)
    do ilam = 1,solarvals%nlam
       solarvals%sigma(ilam) = h2_xsec(cs/solarvals%lam(ilam)*1.0d9)*1e-4
       write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(ilam), solarvals%flux(ilam), solarvals%sigma(ilam)
    end do

    flux_avg(:,:,:) = 0.0d0
    col_avg(:,:,:) = 0.0d0
    counts_avg(:,:,:) = 0

    delx = 2.0*rt/NNX
    dely = 2.0*rt/NNY
    delz = 2.0*rt/NNZ
    delA = delx*dely

    ix = CEILING(NNX/4.0)
    iy = CEILING(NNY/2.0)

    !DO ix = 1,NNX
    xyz(1) = (ix-0.5d0)*delx - rt
    xyz(1) = r_planet*1.1
       !write(*,*) ix
       
       !DO IY = 1,NNY
          xyz(2) = (iy-0.5d0)*dely - rt

          n1 = 0.0d0
          n2 = 0.0d0
          colN = 0.0d0

          DO iz = 1,NNZ
             xyz(3) = (iz-0.5d0)*delz - rt
             
             r = SQRT(SUM(xyz(:)**2))
             xyzs(3) = xyz(3) + R_orbit
             rs = SQRT(SUM(xyzs(:)**2))

             IF (r .le. r_planet) THEN
                colN = HUGE(colN)
                write(*,*) -2, colN, exp(-colN)

             ELSE IF (r .le. r0) THEN
                tinv = sum(solarvals%flux*solarvals%sigma*exp(-colN*solarvals%sigma))*(AU/rs)**2
                !write(*,*) -1, colN, sum(exp(-colN*sigma_solar))/npoints_solar
                write(*,'(3I5,2F7.1,3ES12.3)') -1,-1,-1, r/r_planet, rs/r_planet, &
                     colN, (t_ion_thin*(rs/AU)**2)*tinv !, flux_avg(indr,indt,indp)
             ELSE IF (r .le. rt) THEN
                n1 = n2
                CALL locate_cell_index(xyz,r,indr,indt,indp)   
                n2 = res_n(indr,indt,indp)
                
                colN = colN + 0.5d0*(n1+n2)*delz
                tinv = sum(solarvals%flux*solarvals%sigma*exp(-colN*solarvals%sigma))*(AU/rs)**2

                flux_avg(indr,indt,indp) = flux_avg(indr,indt,indp) + tinv
                col_avg(indr,indt,indp) = col_avg(indr,indt,indp) + colN
                counts_avg(indr,indt,indp) = counts_avg(indr,indt,indp) + 1
                WRITE(*,'(3I5,2F7.1,3ES12.3)') indr,indt,indp, r/r_planet, rs/r_planet, &
                     colN, (t_ion_thin*(rs/AU)**2)*tinv, flux_avg(indr,indt,indp)

             !ELSE  !r>rt
                !WRITE(*,*) 0

             ENDIF

          ENDDO
       !ENDDO
    !ENDDO

    ! scale to average (where needed if NNX,NNy,NNz are too small, otherwise possible divide by zero)
    where (counts_avg .gt. 0)
       flux_avg = flux_avg/counts_avg
       col_avg = col_avg/counts_avg
    elsewhere
       flux_avg = 0.0d0
       col_avg = 0.0d0
    endwhere

    ! compute used quatities
    t_ion_cell(:,:,:) = (1.0d0/F_ion)/flux_avg(:,:,:)
    dP_ion_cell(:,:,:) = 1.0d0 - exp(-dt/t_ion_cell(:,:,:))


    !
    !
    OPEN(UNIT=300, file = './data/results_cell_tion.txt')
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             WRITE(300,'(11ES15.7)') t_ion_cell(ir,it,ip), flux_avg(ir,it,ip), col_avg(ir,it,ip)
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=300)

    STOP

  END SUBROUTINE update_ionization



  ! H ionization cross section from Hummer and Seaton 1963
  FUNCTION h2_xsec(x)

    USE constants, ONLY: pi, hplnk, eV, E0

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



END MODULE photo_ionization
