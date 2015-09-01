!
!  module alea: includes random number subroutines
!    
!    call init_alea()
!
!    r = randn()
!    r(1:3) = randn3()
!    r(1:3) = rand_sphere()
!
!

MODULE alea

  use constants, only: dp

  IMPLICIT NONE

CONTAINS

  !
  ! init random seed from wall-clock, should work on most systems...
  !
  SUBROUTINE init_alea(pid)

    INTEGER, INTENT(IN), OPTIONAL :: pid

    integer :: i, n, s
    integer, allocatable, dimension(:) :: seed

    ! get random number from clock counts (or set equal to input)
    CALL SYSTEM_CLOCK(s)

    ! query seed size, and then set the seed
    CALL RANDOM_SEED(size = n)
    ALLOCATE(seed(n))
    
    IF (PRESENT(pid) .neqv. .TRUE.) THEN
       seed(:) = 0
    ELSE
       DO i = 1,n
          CALL SYSTEM_CLOCK(s)
          seed(i) = abs( mod((s*181)*((pid-83)*359), 104729) )
       ENDDO
    ENDIF

    CALL RANDOM_SEED(PUT = seed)


  END SUBROUTINE init_alea


  !
  ! return single N(0,1) value
  !
  function randn()

    DOUBLE PRECISION, PARAMETER :: pi=3.14159265359d0

    double precision :: randn
    double precision :: r1, r2, s, t

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0d0*log(r1))
    t = 2.0d0*pi*r2

    randn = s*cos(t)
    !randn = s*sin(t) 

  end function randn


  !
  ! return 3-vector of N(0,1) values using the Box-Muller method
  ! note: to get maxwell boltzmann velocity distribution scale by sqrt(kb*T/m)
  function randn3()

    DOUBLE PRECISION, PARAMETER :: pi=3.14159265359d0

    double precision, dimension(3) :: randn3
    double precision :: r1, r2, s, t

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0d0*log(r1))
    t = 2.0d0*pi*r2

    randn3(1) = s*cos(t)
    randn3(2) = s*sin(t)

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0d0*log(r1))
    t = 2.0d0*pi*r2

    randn3(3) = s*cos(t)

  end function randn3

  !
  ! return 3-vector that is uniformly distributed on unit sphere
  !
  function rand_sphere()

    DOUBLE PRECISION, PARAMETER :: pi=3.14159265359d0

    double precision, dimension(3) :: rand_sphere
    double precision :: r1, r2, r, t

    call random_number(r1)
    call random_number(r2)

    rand_sphere(3) = 1d0-2d0*r1
    r = sqrt(1 - rand_sphere(3)**2)
    t = 2.0d0*pi*r2
    rand_sphere(1) = r*cos(t)
    rand_sphere(2) = r*sin(t)

  end function rand_sphere

  ! returns random velocity from Maxwell Boltzmann flux distribution with z being the upward direction
  !  note: this should be scaled by sqrt{kb*T/m}
  ! r1 -> vnorm from mbf cdf
  ! cos(theta)^2 = r2
  ! phi = 2*pi*r3
  function rand_mbfv(rmin,rmax)

    DOUBLE PRECISION, INTENT(IN) :: rmin,rmax

    DOUBLE PRECISION, PARAMETER :: pi=3.14159265359d0
    
    double precision :: rand_mbfv(3)

    double precision :: r1, r2,r3
    double precision :: vnorm

    call random_number(r1)
    call random_number(r2)
    call random_number(r3)

    r1 = rmin + r1*(rmax-rmin)
    vnorm = mbflux(r1)
    rand_mbfv(3) = vnorm*r2**(0.5d0)

    vnorm = vnorm*(1-r2)**(0.5d0)
    r3 = r3*2.0d0*pi
    rand_mbfv(1) = vnorm*sin(r3)
    rand_mbfv(2) = vnorm*cos(r3)

  end function rand_mbfv

  !
  ! computes the speed for Maxwell Boltzmann flux distribution
  !  normalized to vt = sqrt{kT/m}
  !
  function mbflux(r)

    double precision :: mbflux
    double precision :: r

    double precision :: x, xn, expx2, f, fp
    integer :: i

    double precision, PARAMETER :: TOL = 1e-14
    INTEGER, PARAMETER :: NMAX = 50


    ! initial guess, based on taylor series
    x = (4.0d0*r)**(0.25d0)

    ! newton's method loop
    do i =1,NMAX

       expx2 = exp(-0.5d0*x**2)
       f = 1.0d0 - 0.5d0*expx2*(x**2+2.0d0) - r
       fp = 0.5d0*expx2*x**3
       xn = x - f/fp

       ! only allow x>0
       if (xn .gt. 0.0d0) then 
          x = xn
       else
          x = x/2.0d0
       endif

       ! exit loop if converged
       if (abs(f) .lt. TOL) EXIT

    enddo

    mbflux = x

    ! check for convergence
    IF (abs(f) .gt. TOL) THEN
       WRITE(*,*) "alea::mbfux -> maybe a problem"
       IF( mbflux .gt. 1.0d0 .or. mbflux .lt. 0.0d0) THEN
          WRITE(*,*) "alea::mbfux -> didn't converge"
          STOP
       ENDIF
    ENDIF

  end function mbflux

END MODULE alea
