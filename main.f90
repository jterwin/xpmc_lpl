PROGRAM xpmc_xyz


  USE constants_mks
  USE params
  USE alea, ONLY: init_alea
  USE domus, ONLY: init_domus, scale_results, write_results

  implicit none


  write(*,*) ""
  write(*,*) "init"
  CALL init_params()
  CALL init_alea(0)
  CALL init_domus()



  write(*,*) ""
  write(*,*) "sim-ing"
  CALL sim_particles



  write(*,*) ""
  write(*,*) "fixing" 
  CALL scale_results()
  CALL write_results()



CONTAINS

  SUBROUTINE sim_particles()

    USE params
    USE alea
    USE fascis, ONLY: new_particle, move_particle, rotate_as
    USE domus, ONLY: zero_sums, increment_sums, add_sums_to_results

    INTEGER :: i, n
    INTEGER :: step

    DOUBLE PRECISION :: x(3), v(3), r

    DOUBLE PRECISION :: E_0, E_final, E_error
    INTEGER :: E_error_count

    INTEGER :: sum_n_escape, sum_n_return, sum_n_check
    DOUBLE PRECISION :: n_escape, n_return, n_check

    E_error_count = 0
    n_escape = 0.0d0
    n_return = 0.0d0
    n_check = 0.0d0



!!$    DO i = 1,20
!!$       x = rand_sphere()
!!$       v = (/0.0,1.0,0.0/)
!!$
!!$       call rotate_as(v,x)
!!$
!!$       write(*,*) x, v
!!$
!!$    ENDDO

    DO i = 1,nstep_vdf

       write(*,'(I3,A,I3)') i, " of ", nstep_vdf

       sum_n_escape = 0
       sum_n_return = 0
       sum_n_check = 0
       
       CALL zero_sums()

       DO n = 1,N_particles

          CALL new_particle(x,v,r_vdf(i),r_vdf(i+1))

          r = sqrt(sum(x(:)**2))
          E_0 = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r

          IF(E_0 .gt. 0.0d0) THEN
             !write(*,*) E_0, dot_product(x,v)
             sum_n_check = sum_n_check + 1
          ENDIF

          DO step = 1,MAX_STEPS

             CALL move_particle(x,v)
             r = sqrt(sum(x(:)**2)) 

             ! partice excapes top
             IF (r .gt. rt) THEN
                !E_final = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r
                !write(*,*) E_0, E_final
                !IF (E_final .gt. 0.0d0) THEN
                IF (sqrt(sum(v**2)) .gt. v_esc) THEN
                   !WRITE(*,*) 'escaped ', E_0
                   sum_n_escape = sum_n_escape + 1
                   EXIT
                ELSE
                   !WRITE(*,*) 'reflected ', E_0
                   v(:) = v(:) - (2.0d0*dot_product(v,x)/r**2)*x(:)
                   CYCLE
                ENDIF
             ENDIF
             ! particle returns below lb
             IF (r .le. r0) THEN
                IF (E_0 .gt. 0.0d0) THEN
                   write(*,*) "shouldn't be returning"
                ENDIF

                sum_n_return = sum_n_return + 1
                EXIT
             ENDIF

             CALL increment_sums(x,v)

          ENDDO

          IF (step .ge. MAX_STEPS) THEN
             WRITE(*,*) "too long"
          ENDIF

          r = sqrt(sum(x(:)**2))
          E_final = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r
          E_error = (E_final-E_0)/E_0

          IF (ABS(E_error) .gt. 1d-6) THEN
             write(*,'(4ES12.4)') E_0, E_final, E_error, r/r_planet
             E_error_count = E_error_count + 1
          ENDIF

       ENDDO

       n_escape = n_escape + DBLE(sum_n_escape)*w_vdf(i)
       n_return = n_return + DBLE(sum_n_return)*w_vdf(i)
       n_check = n_check + DBLE(sum_n_check)*w_vdf(i)

       CALL add_sums_to_results(w_vdf(i))

    ENDDO

    write(*,*) ""
    write(*,'(10x,2F10.5)') n_escape/n_particles, (1+lam0)*exp(-lam0)
    write(*,'(10x,F10.5)') n_return/n_particles
    write(*,'(10x,F10.5)') n_check/n_particles
    write(*,'(10x,I10)') E_error_count
    write(*,*) 



  END SUBROUTINE sim_particles


END PROGRAM xpmc_xyz
