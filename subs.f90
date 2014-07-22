MODULE subs


CONTAINS

  ! performs rotation Rz(phi)*Ry(theta)*v -> v
  ! where the angles phi and theta come from u
  SUBROUTINE rotate_as(v, u)

    DOUBLE PRECISION, INTENT(INOUT) :: v(3)
    DOUBLE PRECISION, INTENT(IN) :: u(3)

    DOUBLE PRECISION :: vt(3)
    DOUBLE PRECISION :: r, rho, sint, cost, sinp, cosp


    r = sqrt(sum(u(:)**2))
    rho = sqrt(sum(u(1:2)**2))

    sint = rho/r
    cost = u(3)/r
    sinp = u(2)/rho
    cosp = u(1)/rho

    ! rotate about y by theta
    vt(1) = cost*v(1) + sint*v(3)
    vt(2) = v(2)
    vt(3) = -sint*v(1) + cost*v(3)

    ! rotate about z by phi
    v(1) = cosp*vt(1) - sinp*vt(2)
    v(2) = sinp*vt(1) + cosp*vt(2)
    v(3) = vt(3)

!!$    vt = v
!!$    v(1) = cosp*cost*vt(1) - sinp*vt(2) + cosp*sint*vt(3)
!!$    v(2) = sinp*cost*vt(1) + cosp*vt(2) + sinp*sint*vt(3)
!!$    v(3) = -sint*vt(1) + cost*vt(3)

  END SUBROUTINE rotate_as



  ! converts (v_x,v_y,v_z) to (v_r, v_theta, v_phi)
  FUNCTION Vxyz_to_Vrtp(v, x)

    DOUBLE PRECISION :: Vxyz_to_Vrtp(3)
    DOUBLE PRECISION, INTENT(IN) :: v(3), x(3)

    DOUBLE PRECISION :: r, rho

    r = sqrt(sum(x(:)**2))
    rho = sqrt(sum(x(1:2)**2))
    
    Vxyz_to_Vrtp(1) = (x(1)*v(1)+x(2)*v(2)+x(3)*v(3))/r
    Vxyz_to_Vrtp(2) = (x(3)*(x(1)*v(1)+x(2)*v(2))-rho**2*v(3))/(r*rho)
    Vxyz_to_Vrtp(3) = (-x(2)*v(1)+x(1)*v(2))/rho
    
  END FUNCTION Vxyz_to_Vrtp

END MODULE subs
