PROGRAM xpmc

  use constants, only: dp
  USE params
  USE alea, ONLY: init_alea
  USE domus, ONLY: init_domus, scale_results, write_results, read_results
  USE photo_ionization, ONLY: init_ionization, update_ionization, h2_xsec

  use ExtFiles, only: UVstruct, ReadUVstruct

  USE mpi
  
  IMPLICIT NONE

!  INCLUDE 'mpif.h'

  
  INTEGER :: ierr, taskid, numtasks

  integer :: nlam
  type(uvstruct) :: solarvals

  
  ! get MPI information
  write(*,*) ""
  write(*,*) "init"
  call MPI_INIT( ierr )
  call MPI_COMM_RANK( MPI_COMM_WORLD, taskid, ierr )
  call MPI_COMM_SIZE( MPI_COMM_WORLD, numtasks, ierr )
  WRITE(*,*) "starting on ", taskid, " of ", numtasks

  
  ! these can easily be done on each processor separately
  CALL init_params()
  CALL init_alea(taskid)
  CALL init_domus()


  call ReadUVstruct(solarvals)
  do nlam = 1,solarvals%nlam
     solarvals%sigma(nlam) = h2_xsec(cs/solarvals%lam(nlam)*1.0d9)*1e-4
     write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(nlam), solarvals%flux(nlam), solarvals%sigma(nlam)
  end do


  ! these inits are only done on
  IF (taskid == 0) THEN
     CALL read_results()
     CALL init_ionization()
  ENDIF

  
  ! compute forces
  IF (taskid == 0) THEN
     WRITE(*,*) "updating ionization rate"
     CALL update_ionization()
  ENDIF
  
  ! send arrays to all nodes
  call MPI_BARRIER( MPI_COMM_WORLD, ierr )
  CALL my_bcast()

  
  ! do work on each node
  write(*,*) ""
  write(*,*) "sim-ing"
  CALL sim_particles()


  ! reduce results
  write(*,*) ""
  write(*,*) "reducing"
  CALL my_reduce()

  
  ! write out results
  IF (taskid == 0) THEN
     CALL write_results()
  ENDIF




!!$
!!$


  CALL MPI_FINALIZE(ierr)
  STOP



CONTAINS

  SUBROUTINE my_bcast()

    USE photo_ionization, ONLY: t_ion_thin, t_ion_cell
    USE domus, ONLY: nr, ntheta, nphi
    
    INTEGER :: ncells
    ncells = nr*ntheta*nphi

    WRITE(*,*) taskid, t_ion_thin
    CALL MPI_Bcast(t_ion_thin, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_Bcast(t_ion_cell, ncells, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    WRITE(*,*) taskid, t_ion_thin
    
  END SUBROUTINE my_bcast



!!$  SUBROUTINE my_reduce()
!!$
!!$  !DOUBLE PRECISION :: res_n(nr,ntheta,nphi)
!!$  !DOUBLE PRECISION :: res_v(nr,ntheta,nphi,3), res_v2(nr,ntheta,nphi,3)
!!$  !DOUBLE PRECISION :: res_t(nr,ntheta,nphi,4)
!!$  !DOUBLE PRECISION :: res_nxy(nx,ny)
!!$  !DOUBLE PRECISION :: res_hist_vs(nr,ntheta,nphi,nv)
!!$  !DOUBLE PRECISION :: res_hist_vx(nv)
!!$    USE domus, ONLY: nr, ntheta, nphi, nx, ny, nv, res_n, res_v, res_v2, res_t, &
!!$         res_nxy, res_hist_vs, res_hist_vx
!!$
!!$    INTEGER :: ncells
!!$    ncells = nr*ntheta*nphi
!!$
!!$    
!!$    ! reduce results (in place)
!!$    IF (taskid == 0) THEN
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_n, ncells, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_v, ncells*3, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_v2, ncells*3, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_t, ncells*4, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_nxy, nx*ny, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_hist_vs, ncells*nv, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(MPI_IN_PLACE, res_hist_vx, nv, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$    ELSE
!!$       CALL mpi_reduce(res_n, res_n, ncells, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_v, res_v, ncells*3, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_v2, res_v2, ncells*3, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_t, res_t, ncells*4, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_nxy, res_nxy, nx*ny, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_hist_vs, res_hist_vs, ncells*nv, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$       CALL mpi_reduce(res_hist_vx, res_hist_vx, nv, &
!!$            MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!!$    END IF
!!$
!!$    ! compute the average
!!$    IF (taskid == 0) THEN
!!$       res_n   = res_n/numtasks
!!$       res_v   = res_v/numtasks
!!$       res_v2  = res_v2/numtasks
!!$       res_t   = res_t/numtasks
!!$       res_nxy = res_nxy/numtasks
!!$       res_hist_vs  = res_hist_vs/numtasks
!!$       res_hist_vx  = res_hist_vx/numtasks
!!$    ENDIF
!!$    
!!$  END SUBROUTINE my_reduce



  SUBROUTINE my_reduce()


    USE domus, ONLY: nr, ntheta, nphi, nx, ny, nv, res_n, res_v, res_v2, res_t, &
         res_nxy, res_hist_vs, res_hist_vx

  DOUBLE PRECISION :: res2_n(nr,ntheta,nphi)
  DOUBLE PRECISION :: res2_v(nr,ntheta,nphi,3), res2_v2(nr,ntheta,nphi,3)
  DOUBLE PRECISION :: res2_t(nr,ntheta,nphi,4)
  DOUBLE PRECISION :: res2_nxy(nx,ny)
  DOUBLE PRECISION :: res2_hist_vs(nr,ntheta,nphi,nv)
  DOUBLE PRECISION :: res2_hist_vx(nv)
    
    INTEGER :: ncells
    ncells = nr*ntheta*nphi

    ! reduce results
    CALL mpi_reduce(res_n, res2_n, ncells, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_v, res2_v, ncells*3, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_v2, res2_v2, ncells*3, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_t, res2_t, ncells*4, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_nxy, res2_nxy, nx*ny, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_hist_vs, res2_hist_vs, ncells*nv, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL mpi_reduce(res_hist_vx, res2_hist_vx, nv, &
         MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)

    ! compute the average
    IF (taskid == 0) THEN
       res_n   = res2_n/numtasks
       res_v   = res2_v/numtasks
       res_v2  = res2_v2/numtasks
       res_t   = res2_t/numtasks
       res_nxy = res2_nxy/numtasks
       res_hist_vs  = res2_hist_vs/numtasks
       res_hist_vx  = res2_hist_vx/numtasks
    ENDIF
    
  END SUBROUTINE my_reduce


  

  SUBROUTINE sim_particles()

    USE params
    USE alea
    USE fascis, ONLY: new_particle, move_particle
    USE domus, ONLY: zero_results, zero_sums, increment_sums, add_sums_to_results

    USE photo_ionization, ONLY: is_ionized

    INTEGER :: i, n
    INTEGER :: step

    DOUBLE PRECISION :: x(3), v(3), r, xs(3), rs

    DOUBLE PRECISION :: E_0, E_final, E_error
    INTEGER :: E_error_count

    INTEGER :: sum_escape, sum_return, sum_check, sum_ionize
    DOUBLE PRECISION :: n_escape, n_return, n_check, n_ionize


    CALL zero_results()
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


             IF ((rs .gt. 3*r_orbit) .or. (rs .lt. r_star)) THEN
                write(*,*) "gone"
                EXIT
             ENDIF
             
!!$             ! partical escapes top
!!$             IF (r .gt. rt) THEN
!!$                !E_final = 0.5d0*sum(v**2)/vt0**2 - lam0*r0/r
!!$                !write(*,*) E_0, E_final
!!$                !IF (E_final .gt. 0.0d0) THEN
!!$                IF (sqrt(sum(v**2)) .gt. v_esc) THEN
!!$                   !WRITE(*,*) 'escaped ', E_0
!!$                   sum_escape = sum_escape + 1
!!$                   EXIT
!!$                ELSE
!!$                   !WRITE(*,*) 'reflected ', E_0
!!$                   v(:) = v(:) - (2.0d0*dot_product(v,x)/r**2)*x(:)
!!$                   CYCLE
!!$                ENDIF
!!$             ENDIF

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

    CALL scale_results()
    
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
