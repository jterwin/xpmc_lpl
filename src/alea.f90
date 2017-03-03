!
!>  \brief random number subroutines
!    
!    call init_alea()
!
!    r = randn()
!    r(1:3) = randn3()
!    r(1:3) = rand_sphere()
!
!

module alea

  use constants, only: dp

  implicit none

contains

  !
  !>  \brief init random seed from wall-clock, should work on most systems...
  !
  subroutine init_alea(pid)

    integer, intent(in), optional :: pid  !< process id

    integer :: i, n, s
    integer, allocatable, dimension(:) :: seed

    ! get random number from clock counts (or set equal to input)
    call SYSTEM_CLOCK(s)

    ! query seed size, and then set the seed
    call RANDOM_SEED(size = n)
    allocate(seed(n))
    
    if (PRESENT(pid) .neqv. .TRUE.) then
       seed(:) = 0
    else
       do i = 1,n
          call SYSTEM_CLOCK(s)
          seed(i) = abs( mod((s*181)*((pid-83)*359), 104729) )
       enddo
    endif

    call RANDOM_SEED(put = seed)

    deallocate(seed)
    
  end subroutine init_alea


  !
  !>  \brief return single N(0,1) value
  !
  function randn()

    real(dp), parameter :: pi=3.14159265359_dp

    real(dp) :: randn
    real(dp) :: r1, r2, s, t

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0_dp*log(r1))
    t = 2.0_dp*pi*r2

    randn = s*cos(t)
    !randn = s*sin(t) 

  end function randn


  !
  !>  \brief return 3-vector of N(0,1) values using the Box-Muller method
  !>   note: to get maxwell boltzmann velocity distribution scale by sqrt(kb*T/m)
  function randn3()

    real(dp), parameter :: pi=3.14159265359_dp

    real(dp), dimension(3) :: randn3
    real(dp) :: r1, r2, s, t

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0_dp*log(r1))
    t = 2.0_dp*pi*r2

    randn3(1) = s*cos(t)
    randn3(2) = s*sin(t)

    call random_number(r1)
    call random_number(r2)
    s = sqrt(-2.0_dp*log(r1))
    t = 2.0_dp*pi*r2

    randn3(3) = s*cos(t)

  end function randn3

  !
  !>  \brief return 3-vector that is uniformly distributed on unit sphere
  !
  function rand_sphere()

    use constants, only: pi
    !real(dp), parameter :: pi=3.14159265359_dp

    real(dp), dimension(3) :: rand_sphere
    real(dp) :: r1, r2, r, t

    call random_number(r1)
    call random_number(r2)

    rand_sphere(3) = 1.0_dp-2.0_dp*r1
    r = sqrt(1.0_dp - rand_sphere(3)**2)
    t = 2.0_dp*pi*r2
    rand_sphere(1) = r*cos(t)
    rand_sphere(2) = r*sin(t)

  end function rand_sphere

  !
  !>  \brief returns random velocity from Maxwell Boltzmann flux distribution with z being the upward direction
  !>  note: this should be scaled by sqrt{kb*T/m}
  !> r1 -> vnorm from mbf cdf
  !> cos(theta)^2 = r2
  !> phi = 2*pi*r3
  function rand_mbfv(rmin,rmax)

    use constants, only: pi
    
    real(dp), intent(in) :: rmin
    real(dp), intent(in) :: rmax
    
    real(dp) :: rand_mbfv(3)
    real(dp) :: r1, r2,r3
    real(dp) :: vnorm

    call random_number(r1)
    call random_number(r2)
    call random_number(r3)

    r1 = rmin + r1*(rmax-rmin)
    vnorm = mbflux(r1)
    rand_mbfv(3) = vnorm*r2**(0.5_dp)

    vnorm = vnorm*(1-r2)**(0.5_dp)
    r3 = r3*2.0_dp*pi
    rand_mbfv(1) = vnorm*sin(r3)
    rand_mbfv(2) = vnorm*cos(r3)

  end function rand_mbfv

  !
  !>  \brief computes the speed for Maxwell Boltzmann flux distribution
  !>  normalized to vt = sqrt{kT/m}
  !
  function mbflux(r)

    real(dp) :: mbflux
    real(dp) :: r

    real(dp) :: x, xn, expx2, f, fp
    integer :: i

    real(dp), parameter :: TOL = 1e-14
    integer, parameter :: NMAX = 50


    ! initial guess, based on taylor series
    x = (4.0_dp*r)**(0.25_dp)

    ! newton's method loop
    do i =1,NMAX

       expx2 = exp(-0.5_dp*x**2)
       f = 1.0_dp - 0.5_dp*expx2*(x**2+2.0_dp) - r
       fp = 0.5_dp*expx2*x**3
       xn = x - f/fp

       ! only allow x>0
       if (xn .gt. 0.0_dp) then 
          x = xn
       else
          x = x/2.0_dp
       endif

       ! exit loop if converged
       if (abs(f) .lt. TOL) exit

    enddo

    mbflux = x

    ! check for convergence
    if (abs(f) .gt. TOL) then
       write(*,*) "alea::mbfux -> maybe a problem"
       if( mbflux .gt. 1.0_dp .or. mbflux .lt. 0.0_dp) then
          write(*,*) "alea::mbfux -> didn't converge"
          stop
       endif
    endif

  end function mbflux

end module alea
