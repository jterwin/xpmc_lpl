PROGRAM xpmc

  use constants, only: dp
  USE params
  USE alea, ONLY: init_alea
  USE domus, ONLY: init_domus, scale_results, write_results, read_results
  USE photo_ionization, ONLY: init_ionization, update_ionization

  implicit none


  write(*,*) ""
  write(*,*) "init"
  CALL init_params()
  CALL init_alea(0)
  CALL init_domus()
  CALL init_ionization()



  write(*,*) ""
  write(*,*) "sim-ing"
  CALL sim_particles


  write(*,*) ""
  write(*,*) "fixing" 
  CALL scale_results()
  CALL write_results()





!!$
!!$  CALL read_results()
!!$
!!$  CALL update_ionization()






CONTAINS

  SUBROUTINE sim_particles()

    USE params
    USE alea
    USE fascis, ONLY: new_particle, move_particle
    USE domus, ONLY: zero_sums, increment_sums, add_sums_to_results

    USE photo_ionization, ONLY: is_ionized

    INTEGER :: i, n
    INTEGER :: step

    DOUBLE PRECISION :: x(3), v(3), r, xs(3), rs

    DOUBLE PRECISION :: E_0, E_final, E_error
    INTEGER :: E_error_count

    INTEGER :: sum_escape, sum_return, sum_check, sum_ionize
    DOUBLE PRECISION :: n_escape, n_return, n_check, n_ionize

    E_error_count = 0
    n_escape = 0.0d0
    n_return = 0.0d0
    n_check = 0.0d0
    n_ionize = 0.0d0


    DO i = 1,nstep_vdf

       write(*,'(I3,A,I3)') i, " of ", nstep_vdf

       sum_escape = 0
       sum_return = 0
       sum_check = 0
       sum_ionize = 0
       
       CALL zero_sums()

       DO n = 1,N_particles

          !
          CALL new_particle(x,v,r_vdf(i),r_vdf(i+1))

          ! compute initial energy (over vt0**2) for error checking
          !r = sqrt(sum(x(:)**2))
          !E_0 = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r

          r = sqrt(sum(x(:)**2)) 
          xs = x
          xs(1) = xs(1) + r_orbit
          rs = sqrt(sum(xs(:)**2))
          E_0 = 0.5d0*sum(v**2) &
               - omega*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
               + omega*(0.5d0*((x(1)+beta*R_orbit)**2+x(2)**2) &
               + R_orbit**3*(alpha/r + beta/rs) ) )

          IF(E_0 .gt. 0.0d0) THEN
             !write(*,*) E_0, dot_product(x,v)
             sum_check = sum_check + 1
          ENDIF

          !
          DO step = 1,MAX_STEPS

             !
             CALL move_particle(x,v,r,xs,rs)


             !
             IF (is_ionized(x, r, rs)) THEN
                sum_ionize = sum_ionize+1
                EXIT
             ENDIF

             ! partical escapes top
             IF (r .gt. rt) THEN
                !E_final = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r
                !write(*,*) E_0, E_final
                !IF (E_final .gt. 0.0d0) THEN
                IF (sqrt(sum(v**2)) .gt. v_esc) THEN
                   !WRITE(*,*) 'escaped ', E_0
                   sum_escape = sum_escape + 1
                   EXIT
                ELSE
                   !WRITE(*,*) 'reflected ', E_0
                   v(:) = v(:) - (2.0d0*dot_product(v,x)/r**2)*x(:)
                   CYCLE
                ENDIF
             ENDIF

             ! particle returns below lb
             IF (r .le. r0) THEN
!!$                IF (E_0 .gt. 0.0d0) THEN
!!$                   write(*,*) "shouldn't be returning"
!!$                ENDIF
                sum_return = sum_return + 1
                EXIT
             ENDIF

             !
             CALL increment_sums(x,v,r,xs,rs)

          ENDDO

          !
          IF (step .ge. MAX_STEPS) THEN
             WRITE(*,*) "too long"
          ENDIF

          !
          !E_final = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r
          
          E_final = 0.5d0*sum(v**2) &
               - omega*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
               + omega*(0.5d0*((x(1)+beta*R_orbit)**2+x(2)**2) &
               + R_orbit**3*(alpha/r + beta/rs) ) )

          E_error = (E_final-E_0)/E_0

          !
          IF (ABS(E_error) .gt. 1d-6) THEN
             !write(*,'(3ES12.4,F8.2)') E_0/vt0**2, E_final/vt0**2, E_error, r/r_planet
             E_error_count = E_error_count + 1
          ENDIF

       ENDDO

       ! update weighted sums
       n_escape = n_escape + DBLE(sum_escape)*w_vdf(i)
       n_return = n_return + DBLE(sum_return)*w_vdf(i)
       n_check  = n_check  + DBLE(sum_check)*w_vdf(i)
       n_ionize = n_ionize + DBLE(sum_ionize)*w_vdf(i)

       CALL add_sums_to_results(w_vdf(i))


    ENDDO

    !
    ! write out some stuff
    !
    write(*,*) ""
    write(*,'(A20,F10.5,A,F10.5,A)') "Fraction escaped: ", n_escape/n_particles, &
         ", (Jeans: ",(1+lam0)*exp(-lam0), ")"
    write(*,'(A20,F10.5)') "returned: ", n_return/n_particles
    write(*,'(A20,F10.5)') "ionized: ", n_ionize/n_particles
    write(*,*) ""
    write(*,'(A20,F10.5)') "double check: ", n_check/n_particles
    write(*,*) ""
    write(*,'(A20,F10.5)') "energy error", DBLE(E_error_count)/(nstep_vdf*n_particles)
    write(*,*) 


  END SUBROUTINE sim_particles




END PROGRAM xpmc
