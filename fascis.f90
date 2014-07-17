MODULE fascis

  IMPLICIT NONE


CONTAINS


  SUBROUTINE sim_particles()

    USE params
    USE domus, ONLY: zero_sums, increment_sums, add_sums_to_results

    INTEGER :: i, n
    INTEGER :: step

    DOUBLE PRECISION :: x(3), v(3)

    INTEGER :: sum_n_escape, sum_n_return
    DOUBLE PRECISION :: n_escape, n_return
    n_escape = 0.0d0
    n_return = 0.0d0



    DO i = 1,nstep_vdf

       write(*,'(I3,A,I3)') i, " of ", nstep_vdf

       sum_n_escape = 0
       sum_n_return = 0
       
       CALL zero_sums()

       DO n = 1,N_particles

          CALL new_particle(x,v,r_vdf(i),r_vdf(i+1))
          !CALL new_particle(x,v)
          !write(*,*) n, x,v

          DO step = 1,MAX_STEPS
             CALL move_particle(x,v)
             !write(*,*) x,v

             ! partice excapes top
             IF (x(3) .gt. zmax) THEN
                IF (v(3) .gt. v_esc) THEN
                   !WRITE(*,*) step
                   sum_n_escape = sum_n_escape + 1
                   EXIT
                ELSE
                   v(3) = -abs(v(3))
                   CYCLE
                ENDIF
             ENDIF
             ! particle returns below lb
             IF (x(3) .le. zmin) THEN
                sum_n_return = sum_n_return + 1
                EXIT
             ENDIF

             CALL increment_sums(x,v)

          ENDDO

          IF (step .ge. MAX_STEPS) THEN
             WRITE(*,*) "too long"
          ENDIF


       ENDDO

       n_escape = n_escape + DBLE(sum_n_escape)*w_vdf(i)
       n_return = n_return + DBLE(sum_n_return)*w_vdf(i)

       CALL add_sums_to_results(w_vdf(i))

    ENDDO

    write(*,*) ""
    write(*,'(10x,2F10.5)') n_escape/n_particles, exp(-lam0)
    write(*,'(10x,2F10.5)') n_return/n_particles

    write(*,*) 



  END SUBROUTINE sim_particles



  SUBROUTINE new_particle(x, v, rmin,rmax)

    USE params, ONLY: vt0, xmin, xmax, ymin, ymax, zmin
    USE alea, ONLY: rand_mbfv

    DOUBLE PRECISION, INTENT(OUT) :: x(3), v(3)
    DOUBLE PRECISION, INTENT(IN) :: rmin,rmax

    DOUBLE PRECISION :: r1, r2

    CALL random_number(r1)
    CALL random_number(r2)

    x(1) = xmin + r1*(xmax-xmin)
    x(2) = ymin + r2*(ymax-ymin)
    x(3) = zmin

    v(:) = vt0*rand_mbfv(rmin,rmax)

  END SUBROUTINE new_particle



  SUBROUTINE move_particle(x,v)

    USE constants_mks, only: Gcnst
    USE params, ONLY: dt, xmin, xmax, ymin, ymax, M_planet

    DOUBLE PRECISION, INTENT(INOUT) :: x(3), v(3)
    DOUBLE PRECISION :: g1(3), g2(3)



    !x(:) = x(:) + v(:)*dt

    g1(1:2) = 0.0d0
    g1(3) = -Gcnst*M_planet/x(3)**2
    x(:) = x(:) + (v(:) + 0.5d0*g1(:)*dt)*dt

    g2(1:2) = 0.0d0
    g2(3) = -Gcnst*M_planet/x(3)**2
    v(:) = v(:) + 0.5d0*(g1(:)+g2(:))*dt

    if (x(1) .ge. xmax) x(1) = x(1) - (xmax-xmin)
    if (x(1) .lt. xmin) x(1) = x(1) + (xmax-xmin)
    if (x(2) .ge. ymax) x(2) = x(2) - (ymax-ymin)
    if (x(2) .lt. ymin) x(2) = x(2) + (ymax-ymin)

  END SUBROUTINE move_particle


END MODULE fascis
