
!
!> \brief subroutine to simulate particles
!
module fascis

  use constants, only: dp
  implicit none


contains


  !
  !> \brief subroutine to create new particles,
  !>   randomly distributed on the surface
  !>   with a MBF distribution
  !
  subroutine new_particle(x, v, rmin,rmax)

    use params, only: vt0, r0
    use alea, only: rand_mbfv, rand_sphere
    use subs, only: rotate_as

    real(dp), intent(out) :: x(3), v(3)
    real(dp), intent(in) :: rmin, rmax


    x(:) = r0*rand_sphere()
    v(:) = vt0*rand_mbfv(rmin,rmax)
    call rotate_as(v,x)

  end subroutine new_particle


  !
  !> \brief subroutine to time step a particle
  !
  subroutine move_particle(x,v,r,xs,rs)
    
#ifdef ONE_BODY
    use constants, only: Gcnst
    use params, only: dt, M_planet
#else
    use params, only: dt, R_orbit, alpha, beta, w_orbit
#endif

    use photo_pressure, only: photo_pressure_beta
    
    real(dp), intent(inout) :: x(3)    !< position relative to the planet
    real(dp), intent(inout) :: v(3)    !< velocity
    real(dp), intent(inout) :: r       !< radius
    real(dp), intent(inout) :: xs(3)   !< position relative to sun
    real(dp), intent(inout) :: rs      !< radius from the sun
    
    real(dp) :: acc(3)
    real(dp) :: beta_eff

    
    beta_eff = beta - photo_pressure_beta(xs, rs)
    
    
    ! velocity verlet step

    ! velocity half step
    r = sqrt(sum(x(:)**2)) 
    xs = x
    xs(1) = xs(1) + r_orbit
    rs = sqrt(sum(xs(:)**2))

#ifdef ONE_BODY
    acc(:) = -(Gcnst*M_planet/r**3)*x(:)
#else
    acc(:) = -R_orbit**3*(alpha*x(:)/r**3 + beta_eff*xs(:)/rs**3)   ! gravity
    acc(1) = acc(1) + x(1) + beta*R_orbit
    acc(2) = acc(2) + x(2)
    acc(:) = acc(:)*w_orbit                      ! centrifugal
    acc(1) = acc(1) + 2.0_dp*v(2)
    acc(2) = acc(2) - 2.0_dp*v(1)
    acc(:) = acc(:)*w_orbit                      ! coriolis
#endif
    
    v(:) = v(:) + 0.5_dp*acc(:)*dt
    x(:) = x(:) + v(:)*dt


    ! velocity update
    r = sqrt(sum(x(:)**2)) 
    xs = x
    xs(1) = xs(1) + r_orbit
    rs = sqrt(sum(xs(:)**2))

#ifdef ONE_BODY
    acc(:) = -(Gcnst*M_planet/r**3)*x(:)
#else
    acc(:) = -R_orbit**3*(alpha*x(:)/r**3 + beta_eff*xs(:)/rs**3)   ! gravity
    acc(1) = acc(1) + x(1) + beta*R_orbit
    acc(2) = acc(2) + x(2)
    acc(:) = acc(:)*w_orbit                      ! centrifugal
    acc(1) = acc(1) + 2.0_dp*v(2)
    acc(2) = acc(2) - 2.0_dp*v(1)
    acc(:) = acc(:)*w_orbit                      ! coriolis
#endif

    v(:) = v(:) + 0.5_dp*acc(:)*dt


  end subroutine move_particle



!!$  ! performs rotation Rz(phi)*Ry(theta)*v -> v
!!$  ! where the angles phi and theta come from u
!!$  subroutine rotate_as(v, u)
!!$
!!$    real(dp), intent(INOUT) :: v(3)
!!$    real(dp), intent(IN) :: u(3)
!!$
!!$    real(dp) :: vt(3)
!!$    real(dp) :: r, rho, sint, cost, sinp, cosp
!!$
!!$
!!$    r = sqrt(sum(u(:)**2))
!!$    rho = sqrt(sum(u(1:2)**2))
!!$
!!$    sint = rho/r
!!$    cost = u(3)/r
!!$    sinp = u(2)/rho
!!$    cosp = u(1)/rho
!!$
!!$    ! rotate about y by theta
!!$    vt(1) = cost*v(1) + sint*v(3)
!!$    vt(2) = v(2)
!!$    vt(3) = -sint*v(1) + cost*v(3)
!!$
!!$    ! rotate about z by phi
!!$    v(1) = cosp*vt(1) - sinp*vt(2)
!!$    v(2) = sinp*vt(1) + cosp*vt(2)
!!$    v(3) = vt(3)
!!$
!!$
!!$    !vt = v
!!$    !v(1) = cosp*cost*vt(1) - sinp*vt(2) + cosp*sint*vt(3)
!!$    !v(2) = sinp*cost*vt(1) + cosp*vt(2) + sinp*sint*vt(3)
!!$    !v(3) = -sint*vt(1) + cost*vt(3)
!!$
!!$  end subroutine rotate_as


end module fascis
