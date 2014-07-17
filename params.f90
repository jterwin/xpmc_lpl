MODULE params

  use constants_mks
  implicit none


  INTEGER :: N_particles = 100
  DOUBLE PRECISION :: dt = 10.0d0
  DOUBLE PRECISION :: F_ion = 1.0d0 


  INTEGER :: MAX_STEPS = 10000000

  DOUBLE PRECISION :: x_vdf(20), r_vdf(20), w_vdf(20)
  INTEGER :: nstep_vdf

  DOUBLE PRECISION, PARAMETER :: M_jupiter = 1.8986d27
  DOUBLE PRECISION, PARAMETER :: R_jupiter = 69911.0d3
  DOUBLE PRECISION, PARAMETER :: M_sun = 1.98855e30
  DOUBLE PRECISION, PARAMETER :: R_sun = 6.955d8

  DOUBLE PRECISION, PARAMETER :: M_planet =  0.714d0*M_jupiter
  DOUBLE PRECISION, PARAMETER :: R_planet =   1.38d0*R_jupiter
  DOUBLE PRECISION, PARAMETER :: M_star =    1.148d0*M_sun
  DOUBLE PRECISION, PARAMETER :: R_star =      1.146*R_sun
  DOUBLE PRECISION, PARAMETER :: R_orbit = 0.04747d0*AU




  ! ok, now some constant for the non-inertial frame
  double precision, parameter :: omega = sqrt(Gcnst*(M_planet+M_star)/R_orbit**3) !2.0d0*pi/T_orb
  double precision, parameter :: alpha = M_planet/(M_planet+M_star)
  double precision, parameter :: beta = M_star/(M_planet+M_star)


  ! starting values from Tommi

  double precision, parameter :: r0 = 1.75d0*R_planet
  double precision, parameter :: T0 = 11627.85d0
  double precision, parameter :: n0 = 9.2917d13



  DOUBLE PRECISION, PARAMETER :: xmin = 0.0d0, xmax = 0.2d0*R0
  DOUBLE PRECISION, PARAMETER :: ymin = 0.0d0, ymax = 0.2d0*R0
  DOUBLE PRECISION, PARAMETER :: zmin = 1.0*r0, zmax = 11.0*r0


  !double precision, parameter :: rt = 41.75d0*R_planet

  !
  double precision, parameter :: vt0 = sqrt(rkb*T0/amu)
  double precision, parameter :: lam0 = (Gcnst*M_planet*amu)/(r0*rkb*T0)
  double precision, parameter :: H0 = r0/lam0
  double precision, parameter :: v_esc = sqrt(2.0d0*Gcnst*M_planet/zmax)

  double precision :: F, W


CONTAINS

  subroutine init_params()

    INTEGER :: i
    NAMELIST /run_inputs/ N_particles, dt, F_ion, x_vdf


    ! load from 'inputs.txt'
    x_vdf(:) = -1
    open(unit=8,file="inputs.txt", status='OLD', recl=80, delim='APOSTROPHE')
    read(unit=8,nml=run_inputs)
    close(unit=8)

    F = 0.25d0*vt0*sqrt(8.0d0/pi)
    W = F*(4.0d0*pi*r0**2)*dt/N_particles


    ! write out some key values
    write(*,"(A15,ES10.4)") "vt0 = ", vt0
    write(*,"(A15,ES10.4)") "lambda_0 = ", lam0
    write(*,"(A15,ES10.4,A,ES10.4,A)") "H0 = ", H0, ", = ",H0/r0,",r_0"
    write(*,"(A15,ES10.4)") "kn0 ~ ", (n0*H0*3e-19)**(-1)
    !write(*,*) "jeans fraction = ", (1+lam0)*exp(-lam0)

    write(*,"(A15,ES10.4)") "Rstar/rp = ", R_star/R_planet
    write(*,"(A15,ES10.4)") "Rsp/Rp = ", R_orbit/R_planet 
    write(*,"(A15,ES10.4)") "2*pi*rsp/vt = ", 2.0d0*pi*r_orbit/vt0
    !write(*,*) "T_orb = ", T_orb

    
    ! interpret x_vdf
    nstep_vdf = count(x_vdf .ge. 0.0)
    IF (nstep_vdf .gt. 1) THEN
       FORALL(i=1:nstep_vdf) r_vdf(i) = 1.0d0-0.5d0*exp(-0.5d0*x_vdf(i)**2)*(x_vdf(i)**2+2.0d0)
       r_vdf(nstep_vdf+1) = 1.0d0
    ELSE
       nstep_vdf = 1
       r_vdf(1) = 0.0d0
       r_vdf(2) = 1.0d0
    ENDIF
    FORALL(i=1:nstep_vdf) w_vdf(i) = r_vdf(i+1)-r_vdf(i)

    WRITE(*,*) ""
    WRITE(*,"(5x,A,I2,A)") "Using ",nstep_vdf, " vdf bins" 
    do i = 1, nstep_vdf
       write(*,"(2F10.4,ES12.4)") x_vdf(i), r_vdf(i), w_vdf(i)
    ENDDO
    write(*,*) 1.0d0-sum(w_vdf(1:nstep_vdf))

  end subroutine init_params


END MODULE params
