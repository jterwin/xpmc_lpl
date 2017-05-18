
!
!> \brief subroutine to simulate particles
!
module fascis

  use constants, only: dp
  implicit none

  integer :: nstep_vdf
  real(dp) :: x_vdf(20), r_vdf(20), w_vdf(20)

contains


  !>  \brief simulates the particles
  !>  creates particles according to vdf, updates sums in regnum
  !>  checks for ionization, escape
  subroutine sim_particles(all_views)

    use params
    use alea
    use regnum, only: zero_sums, zero_results, increment_sums, add_sums_to_results

    use photo_ionization, only: is_ionized

    logical, intent(in) :: all_views
    
    integer :: i, n
    integer :: step

    real(dp) :: x(3), v(3), r, xs(3), rs

    integer :: sum_escape, sum_return, sum_check, sum_ionize
    real(dp) :: n_escape, n_return, n_check, n_ionize

    n_escape = 0.0_dp
    n_return = 0.0_dp
    n_check = 0.0_dp
    n_ionize = 0.0_dp
    call zero_results()


    do i = 1, nstep_vdf

       write(*,'(I3,A,I3)') i, " of ", nstep_vdf

       sum_escape = 0
       sum_return = 0
       sum_check = 0
       sum_ionize = 0
       call zero_sums()

       do n = 1, N_particles

          !
          call new_particle(x, v, r_vdf(i), r_vdf(i+1))
          r = sqrt(sum(x(:)**2))

          xs = x
          xs(1) = xs(1) + R_orbit
          rs = sqrt(sum(xs(:)**2))

!!$          ! compute initial energy (over vt0**2) for error checking
!!$          !r = sqrt(sum(x(:)**2))
!!$          !E_0 = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r
!!$          E_0 = 0.5_dp*sum(v**2) &
!!$               - w_orbit*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
!!$               + w_orbit*(0.5_dp*((x(1)+beta*R_orbit)**2+x(2)**2) &
!!$               + R_orbit**3*(alpha/r + beta/rs) ) )


          !
          do step = 1,MAX_STEPS

             !
             call move_particle(x, v, r, xs, rs)

             !
             if (is_ionized(xs, rs)) then
                sum_ionize = sum_ionize + 1
                exit
             endif

#ifdef ONE_BODY
             ! partical escapes top
             if (r > rt) then
                !E_final = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r
                !write(*,*) E_0, E_final
                !if (E_final .gt. 0.0_dp) then
                if (sqrt(sum(v**2)) > v_esc) then
                   !write(*,*) 'escaped ', E_0
                   sum_escape = sum_escape + 1
                   exit
                else
                   !write(*,*) 'reflected ', E_0
                   v(:) = v(:) - (2.0_dp*dot_product(v,x)/r**2)*x(:)
                   cycle
                endif
             end if
#else
             ! escape from sim
             if (rs > 2.0_dp*R_orbit) then
                sum_escape = sum_escape + 1
                exit
             end if
#endif

             ! particle returns below lb
             if (r < r0) then
!!$                if (E_0 .gt. 0.0_dp) then
!!$                   write(*,*) "shouldn't be returning"
!!$                endif
                sum_return = sum_return + 1
                exit
             end if

             !
             call increment_sums(x, v, r, xs, rs, all_views)

          end do

          !
          if (step .ge. MAX_STEPS) then
             write(*,*) "too long"
          end if

!!$          !
!!$          !E_final = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r
!!$          E_final = 0.5_dp*sum(v**2) &
!!$               - w_orbit*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
!!$               + w_orbit*(0.5_dp*((x(1)+beta*R_orbit)**2+x(2)**2) &
!!$               + R_orbit**3*(alpha/r + beta/rs) ) )
!!$          E_error = (E_final-E_0)/E_0
!!$
!!$          !
!!$          if (abs(E_error) > 1d-6) then
!!$             !write(*,'(3ES12.4,F8.2)') E_0/vt0**2, E_final/vt0**2, E_error, r/r_planet
!!$             E_error_count = E_error_count + 1
!!$          endif

       end do

       ! update weighted sums
       call add_sums_to_results(w_vdf(i), all_views)
       n_escape = n_escape + real(sum_escape, dp)*w_vdf(i)
       n_return = n_return + real(sum_return, dp)*w_vdf(i)
       n_ionize = n_ionize + real(sum_ionize, dp)*w_vdf(i)


    end do

    !
    ! write out some stuff
    !
    write(*,*) ""
    write(*,'(A20,F10.5,A,F10.5,A)') "Fraction escaped: ", n_escape/n_particles, &
         ", (Jeans: ",(1+lam0)*exp(-lam0), ")"
    write(*,'(A20,F10.5)') "returned: ", n_return/n_particles
    write(*,'(A20,F10.5)') "ionized: ", n_ionize/n_particles
    write(*,*) ""
!!$    write(*,'(A20,F10.5)') "double check: ", n_check/n_particles
!!$    write(*,'(A20,F10.5)') "energy error", DBLE(E_error_count)/(nstep_vdf*n_particles)
    write(*,*) ""


  end subroutine sim_particles



  !> \brief subroutine to create new particles,
  !>   randomly distributed on the surface
  !>   with a MBF distribution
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


    beta_eff = beta - photo_pressure_beta(xs, v, rs)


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
