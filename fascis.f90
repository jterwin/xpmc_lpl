MODULE fascis

  use constants, only: dp
  IMPLICIT NONE


CONTAINS



  SUBROUTINE new_particle(x, v, rmin,rmax)

    USE params, ONLY: vt0, r0
    USE alea, ONLY: rand_mbfv, rand_sphere
    USE subs, ONLY: rotate_as

    DOUBLE PRECISION, INTENT(OUT) :: x(3), v(3)
    DOUBLE PRECISION, INTENT(IN) :: rmin, rmax


    x(:) = r0*rand_sphere()
    v(:) = vt0*rand_mbfv(rmin,rmax)
    CALL rotate_as(v,x)

  END SUBROUTINE new_particle



  SUBROUTINE move_particle(x,v,r,xs,rs)

    USE constants, only: Gcnst
    USE params, ONLY: dt, r_orbit, alpha, beta, omega

    DOUBLE PRECISION, INTENT(INOUT) :: x(3), v(3), r, xs(3), rs
    DOUBLE PRECISION :: acc(3)

    DOUBLE PRECISION :: beta_eff

    beta_eff = beta - 0.0d0
    
    
    ! velocity verlet step

    ! velocity half step
    r = sqrt(sum(x(:)**2)) 
    xs = x
    xs(1) = xs(1) + r_orbit
    rs = sqrt(sum(xs(:)**2))

    !acc(:) = -(Gcnst*M_planet/r**3)*x(:)
    acc(:) = -R_orbit**3*(alpha*x(:)/r**3 + beta_eff*xs(:)/rs**3)   ! gravity
    acc(1) = acc(1) + x(1) + beta*R_orbit
    acc(2) = acc(2) + x(2)
    acc(:) = acc(:)*omega                      ! centrifugal
    acc(1) = acc(1) + 2.0d0*v(2)
    acc(2) = acc(2) - 2.0d0*v(1)
    acc(:) = acc(:)*omega                      ! coriolis

    v(:) = v(:) + 0.5d0*acc(:)*dt
    x(:) = x(:) + v(:)*dt


    ! velocity update
    r = sqrt(sum(x(:)**2)) 
    xs = x
    xs(1) = xs(1) + r_orbit
    rs = sqrt(sum(xs(:)**2))

    !acc(:) = -(Gcnst*M_planet/r**3)*x(:)
    acc(:) = -R_orbit**3*(alpha*x(:)/r**3 + beta_eff*xs(:)/rs**3)   ! gravity
    acc(1) = acc(1) + x(1) + beta*R_orbit
    acc(2) = acc(2) + x(2)
    acc(:) = acc(:)*omega                      ! centrifugal
    acc(1) = acc(1) + 2.0d0*v(2)
    acc(2) = acc(2) - 2.0d0*v(1)
    acc(:) = acc(:)*omega                      ! coriolis

    v(:) = v(:) + 0.5d0*acc(:)*dt


  END SUBROUTINE move_particle



!!$  ! performs rotation Rz(phi)*Ry(theta)*v -> v
!!$  ! where the angles phi and theta come from u
!!$  SUBROUTINE rotate_as(v, u)
!!$
!!$    DOUBLE PRECISION, INTENT(INOUT) :: v(3)
!!$    DOUBLE PRECISION, INTENT(IN) :: u(3)
!!$
!!$    DOUBLE PRECISION :: vt(3)
!!$    DOUBLE PRECISION :: r, rho, sint, cost, sinp, cosp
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
!!$  END SUBROUTINE rotate_as


END MODULE fascis
