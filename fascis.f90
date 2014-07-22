MODULE fascis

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



  SUBROUTINE move_particle(x,v)

    USE constants_mks, only: Gcnst
    USE params, ONLY: dt, M_planet

    DOUBLE PRECISION, INTENT(INOUT) :: x(3), v(3)
    DOUBLE PRECISION :: a1(3), a2(3)

    DOUBLE PRECISION :: r

    ! velocity verlet step, using mid-point velocity
    r = sqrt(sum(x(:)**2)) 
    a1(:) = -(Gcnst*M_planet/r**3)*x(:)
    v(:) = v(:) + 0.5d0*a1(:)*dt
    x(:) = x(:) + v(:)*dt

    r = sqrt(sum(x(:)**2)) 
    a1(:) = -(Gcnst*M_planet/r**3)*x(:)
    v(:) = v(:) + 0.5d0*a1(:)*dt

!!$    ! velocity verlet step
!!$    r = sqrt(sum(x(:)**2)) 
!!$    a1(:) = -(Gcnst*M_planet/r**3)*x(:)
!!$    x(:) = x(:) + (v(:) + 0.5d0*a1(:)*dt)*dt
!!$
!!$    r = sqrt(sum(x(:)**2)) 
!!$    a2(:) = -(Gcnst*M_planet/r**3)*x(:)
!!$    v(:) = v(:) + 0.5d0*(a1(:)+a2(:))*dt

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
