!
!> \brief program to simulate exoplanet carona (using mpi)
!
program xpmc_mpi

  use constants, only: dp
  use params, only: N_particles, dt, F_ion
  use alea, only: init_alea
  use regnum, only: init_regnum, scale_results, write_results, read_results
  use photo_ionization, only: update_ionization, write_ionization
  use mpi

  implicit none


  integer :: i
  integer :: nstep_vdf
  real(dp) :: x_vdf(20), r_vdf(20), w_vdf(20)
  character(len=128) :: infile, outfile
  
  integer :: ierr, taskid, numtasks

  NAMELIST /run_inputs/ N_particles, dt, F_ion, x_vdf, infile, outfile


  ! get MPI information
  call MPI_INIT( ierr )
  call MPI_COMM_RANK( MPI_COMM_WORLD, taskid, ierr )
  call MPI_COMM_SIZE( MPI_COMM_WORLD, numtasks, ierr )
  write(*,*) "starting on ", taskid, " of ", numtasks


  ! load from 'inputs.txt'
  x_vdf(:) = -1.0_dp
  infile = "tommi"
  outfile = "restart.h5"
  open(unit=8,file="inputs.txt", status='OLD', recl=80, delim='APOSTROPHE')
  read(unit=8,nml=run_inputs)
  close(unit=8)

  ! interpret x_vdf
  nstep_vdf = count(x_vdf >= 0.0_dp)
  if (nstep_vdf .gt. 1) then
     FORALL(i=1:nstep_vdf) r_vdf(i) = 1.0_dp-0.5_dp*exp(-0.5_dp*x_vdf(i)**2)*(x_vdf(i)**2+2.0_dp)
     r_vdf(nstep_vdf+1) = 1.0_dp
  else
     nstep_vdf = 1
     r_vdf(1) = 0.0_dp
     r_vdf(2) = 1.0_dp
  endif
  FORALL(i=1:nstep_vdf) w_vdf(i) = r_vdf(i+1)-r_vdf(i)

  write(*,*) outfile, nstep_vdf
  
  call init_alea(taskid)
  call init_regnum()

  if (taskid == 0) then
     call print_stuff_init()
  endif
  
  if (taskid == 0) then
     call init_hdf_file(outfile)
  endif

  ! these inits are only done on NODE 0
  if (taskid == 0) then
     call read_results(infile)
     !call init_hdf_file(outfile)
     !call write_results(outfile, 'init')

     !call init_ionization()
  endif

  ! compute forces
  if (taskid == 0) then
     call update_ionization()
  endif

  ! send arrays to all nodes
  call MPI_BARRIER( MPI_COMM_WORLD, ierr )
  call my_bcast()

  ! write out inititial state
  if (taskid == 0) then
     call write_results(outfile, 'init')
     !call write_ionization(outfile, 'init')
  endif

  ! do work on each node
  write(*,*) "sim-ing"
  call sim_particles()

  call MPI_BARRIER( MPI_COMM_WORLD, ierr )

  ! reduce results
  write(*,*) "reducing"
  call my_reduce()

  !
  if (taskid == 0) then
     call scale_results()
  end if
  call MPI_BARRIER( MPI_COMM_WORLD, ierr )
  
  write(*,*) "returned before"
  
  if (taskid == 0) then
     call write_results(outfile, 'final')
     call write_ionization(outfile, 'final')
  endif
  ! write out results
!!$  if (taskid == 0) then
     !call write_results('restart.txt')
     !call write_ionization('restart.txt')
    
!!$     call write_ionization(outfile, 'final')
  write(*,*) "returned after"
!!$  endif


  call MPI_BARRIER( MPI_COMM_WORLD, ierr )

  call MPI_FINALIZE(ierr)
  write(*,*) "all done"

contains

  subroutine print_stuff_init()

    use constants, only: pi
    use params, only: vt0, lam0, H0, r0, n0, R_star, R_planet, R_orbit
    use regnum, only: plrtp_delr, plrtp_deltheta, plrtp_delphi, plxyz_delx, plxyz_dely, plxyz_delz

    
    !F = 0.25_dp*vt0*sqrt(8.0_dp/pi)
    !W = F*(4.0_dp*pi*r0**2)*dt/N_particles

    !write(*,*) n0*vt0/sqrt(2.0_dp*pi)*amu*(4.0_dp*pi*r0**2)

    ! write out some key values
    write(*,"(A15,ES10.4)") "lambda_0 = ", lam0
    write(*,"(A15,ES10.4,A,F10.5,A)") "H0 = ", H0, ", = ",H0/r0,"*r_0"
    write(*,"(A15,ES10.4)") "kn0 ~ ", 1.0_dp/(n0*H0*3e-19)
    write(*,*) "jeans fraction = ", (1.0_dp+lam0)*exp(-lam0)

    write(*,"(A15,ES10.4)") "Rstar/rp = ", R_star/R_planet
    write(*,"(A15,ES10.4)") "Rsp/Rp = ", R_orbit/R_planet 
    write(*,"(A15,ES10.4)") "2*pi*rsp/vt = ", 2.0_dp*pi*r_orbit/vt0
    !write(*,*) "T_orb = ", T_orb

    write(*,*) ""
    write(*,"(5x,A,I2,A)") "Using ",nstep_vdf, " vdf bins" 
    do i = 1, nstep_vdf
       write(*,"(2F10.4,ES12.4)") x_vdf(i), r_vdf(i), w_vdf(i)
    enddo
    !write(*,*) 1.0_dp-sum(w_vdf(1:nstep_vdf))

    write(*,"(A15,ES10.4)") "vt0 = ", vt0
    write(*,*) "    r step", vt0*dt/plrtp_delr
    write(*,*) "theta step", vt0*dt/(r0*plrtp_deltheta)
    write(*,*) "  phi step", vt0*dt/(r0*plrtp_delphi)
    write(*,*) "   plrtp_delr/H0", plrtp_delr/H0


  end subroutine print_stuff_init


  !>  \brief initialize 
  subroutine init_hdf_file(filename)

    use params, only: N_particles, dt, F_ion, R_planet, R_star, R_orbit, w_orbit, vt0
    use hdf5_utils

    character(len=*), intent(in) :: filename
    integer(HID_T) :: file_id

    !
    call hdf_open_file(file_id, trim(filename), STATUS='REPLACE')
    write(*,*) 'init_hdf_file: ',file_id, filename

    ! write parameters
    call hdf_write_attribute(file_id, "", "N_particles", N_particles)
    call hdf_write_attribute(file_id, "", "dt", dt)
    call hdf_write_attribute(file_id, "", "F_ion", F_ion)

    call hdf_write_attribute(file_id, "", "R_planet", R_planet)
    call hdf_write_attribute(file_id, "", "R_star", R_star)
    call hdf_write_attribute(file_id, "", "R_orbit", R_orbit)
    call hdf_write_attribute(file_id, "", "w_orbit", w_orbit)
    call hdf_write_attribute(file_id, "", "vt0", vt0)
 
    !
    call hdf_close_file(file_id)
    
  end subroutine init_hdf_file


  
  subroutine my_bcast()

    use regnum, only: plrtp_n, plrtp_t
    use photo_ionization, ONLY: t_ion_thin, t_ion_cell, dp_ion_cell, flux_avg, col_avg
    use regnum, ONLY: plrtp_nr, plrtp_ntheta, plrtp_nphi

    integer :: root
    integer :: ncells, ncells3, ncells4
    
    root = 0
    
    ncells = plrtp_nr*plrtp_ntheta*plrtp_nphi
    ncells3 = 3.0_dp*ncells
    ncells4 = 4.0_dp*ncells

    write(*,*) taskid, t_ion_thin
    
    call MPI_Bcast(plrtp_n, ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(plrtp_t, ncells4, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    
    call MPI_Bcast(t_ion_thin,       1, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(t_ion_cell,  ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(dp_ion_cell, ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(flux_avg, ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(col_avg, ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    
    write(*,*) taskid, t_ion_thin

  end subroutine my_bcast





  subroutine my_reduce()

    use regnum, ONLY: plrtp_nr, plrtp_ntheta, plrtp_nphi, plrtp_nvs, plrtp_n, plrtp_v, plrtp_v2, plrtp_vs, &
         plxyz_nx, plxyz_ny, plxyz_nz, plxyz_colnxy, plxyz_colnyz, plxyz_colnxz, &
         staryz_ny, staryz_nz, staryz_nv, staryz_coln, staryz_colnv, &
         startran_ny, startran_nz, startran_ntrans, startran_coln

    
    real(dp) :: plrtp2_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)
    real(dp) :: plrtp2_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)
    real(dp) :: plrtp2_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)
    real(dp) :: plrtp2_vs(plrtp_nr,plrtp_ntheta,plrtp_nphi,plrtp_nvs)

    real(dp) :: plxyz2_colnxy(plxyz_nx,plxyz_ny)
    real(dp) :: plxyz2_colnyz(plxyz_ny,plxyz_nz)
    real(dp) :: plxyz2_colnxz(plxyz_nx,plxyz_nz)

    real(dp) :: staryz2_coln(staryz_ny, staryz_nz)
    real(dp) :: staryz2_colnv(staryz_nv, staryz_ny, staryz_nz)

    real(dp) :: startran2_coln(startran_ny, startran_nz, startran_ntrans)
    !real(dp) :: startran2_coln(startran_nv, startran_ny, startran_nz, startran_ntrans)

    integer :: ncells
    ncells = plrtp_nr*plrtp_ntheta*plrtp_nphi

    ! reduce results
    call mpi_allreduce(plrtp_n, plrtp2_n, ncells, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(plrtp_v, plrtp2_v, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(plrtp_v2, plrtp2_v2, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(plrtp_vs, plrtp2_vs, ncells*plrtp_nvs, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    
    call mpi_allreduce(plxyz_colnxy, plxyz2_colnxy, plxyz_nx*plxyz_ny, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(plxyz_colnyz, plxyz2_colnyz, plxyz_ny*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(plxyz_colnxz, plxyz2_colnxz, plxyz_nx*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    
    call mpi_allreduce(staryz_coln, staryz2_coln, staryz_ny*staryz_nz, &
         MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)
    call mpi_allreduce(staryz_colnv, staryz2_colnv, staryz_ny*staryz_nz*staryz_nv, &
         MPI_DOUBLE_PRECISION, MPI_sum, MPI_COMM_WORLD, ierr)

    call mpi_allreduce(startran_coln, startran2_coln, startran_ny*startran_nz*startran_ntrans, &
         MPI_DOUBLE_PRECISION, MPI_sum,  MPI_COMM_WORLD, ierr)
    !call mpi_reduce(startran_colnv, startran2_colnv, startran_ny*startran_nz*startran_nv*startran_ntrans, &
    !     MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    
    
    ! compute the average
    
    plrtp_n   = plrtp2_n/numtasks
    plrtp_v   = plrtp2_v/numtasks
    plrtp_v2  = plrtp2_v2/numtasks

    plxyz_colnxy = plxyz2_colnxy/numtasks
    plxyz_colnyz = plxyz2_colnyz/numtasks
    plxyz_colnxz = plxyz2_colnxz/numtasks

    staryz_coln = staryz2_coln/numtasks
    staryz_colnv = staryz2_colnv/numtasks

    startran_coln = startran2_coln/numtasks
    !startran_colnv = startran2_colnv/numtasks


!!$        ! reduce results
!!$    call mpi_reduce(plrtp_n, plrtp2_n, ncells, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(plrtp_v, plrtp2_v, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(plrtp_v2, plrtp2_v2, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(plrtp_vs, plrtp2_vs, ncells*plrtp_nvs, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    
!!$    call mpi_reduce(plxyz_colnxy, plxyz2_colnxy, plxyz_nx*plxyz_ny, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(plxyz_colnyz, plxyz2_colnyz, plxyz_ny*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(plxyz_colnxz, plxyz2_colnxz, plxyz_nx*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    
!!$    call mpi_reduce(staryz_coln, staryz2_coln, staryz_ny*staryz_nz, &
!!$         MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    call mpi_reduce(staryz_colnv, staryz2_colnv, staryz_ny*staryz_nz*staryz_nv, &
!!$         MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$
!!$    call mpi_reduce(startran_coln, startran2_coln, startran_ny*startran_nz*startran_ntrans, &
!!$         MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    !call mpi_reduce(startran_colnv, startran2_colnv, startran_ny*startran_nz*startran_nv*startran_ntrans, &
!!$    !     MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
!!$    
!!$
!!$    ! compute the average
!!$    if (taskid == 0) then
!!$       plrtp_n   = plrtp2_n/numtasks
!!$       plrtp_v   = plrtp2_v/numtasks
!!$       plrtp_v2  = plrtp2_v2/numtasks
!!$       
!!$       plxyz_colnxy = plxyz2_colnxy/numtasks
!!$       plxyz_colnyz = plxyz2_colnyz/numtasks
!!$       plxyz_colnxz = plxyz2_colnxz/numtasks
!!$
!!$       staryz_coln = staryz2_coln/numtasks
!!$       staryz_colnv = staryz2_colnv/numtasks
!!$
!!$       startran_coln = startran2_coln/numtasks
!!$       !startran_colnv = startran2_colnv/numtasks
!!$    endif

    call MPI_BARRIER( MPI_COMM_WORLD, ierr )

  end subroutine my_reduce




  subroutine sim_particles()

    use params
    use alea
    use fascis, ONLY: new_particle, move_particle
    use regnum, ONLY: zero_results, zero_sums, increment_sums, add_sums_to_results

    use photo_ionization, ONLY: is_ionized

    integer :: i, n
    integer :: step

    real(dp) :: x(3), v(3), r, xs(3), rs

    real(dp) :: E_0, E_final, E_error
    integer :: E_error_count

    integer :: sum_escape, sum_return, sum_check, sum_ionize
    real(dp) :: n_escape, n_return, n_check, n_ionize

    integer :: sum_tion
    real(dp) :: tavg_ion


    call zero_results()
    E_error_count = 0
    n_escape = 0.0_dp
    n_return = 0.0_dp
    n_check = 0.0_dp
    n_ionize = 0.0_dp
    tavg_ion = 0.0_dp


    do i = 1,nstep_vdf

       write(*,'(I3,A,I3)') i, " of ", nstep_vdf

       sum_escape = 0
       sum_return = 0
       sum_check = 0
       sum_ionize = 0
       sum_tion = 0
       call zero_sums()

       do n = 1,N_particles

          !
          call new_particle(x,v,r_vdf(i),r_vdf(i+1))

          ! compute initial energy (over vt0**2) for error checking
#ifdef ONE_BODY
          r = sqrt(sum(x(:)**2))
          E_0 = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r
#else
          r = sqrt(sum(x(:)**2)) 
          xs = x
          xs(1) = xs(1) + r_orbit
          rs = sqrt(sum(xs(:)**2))
          E_0 = 0.5_dp*sum(v**2) &
               - w_orbit*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
               + w_orbit*(0.5_dp*((x(1)+beta*R_orbit)**2+x(2)**2) &
               + R_orbit**3*(alpha/r + beta/rs) ) )
#endif
          
          if(E_0 .gt. 0.0_dp) then
             !write(*,*) E_0, dot_product(x,v)
             sum_check = sum_check + 1
          endif

          !
          do step = 1,MAX_STEPS

             !
             call move_particle(x,v,r,xs,rs)


             !
             if (is_ionized(x, r, rs)) then
                sum_ionize = sum_ionize+1
                sum_tion = sum_tion + step
                exit
             endif

             if ((rs .gt. 3*r_orbit) .or. (rs .lt. r_star)) then
                write(*,*) "gone"
                exit
             endif

#ifdef ONE_BODY
             ! partical escapes top
             if (r .gt. rt) then
                !E_final = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r
                !write(*,*) E_0, E_final
                !if (E_final .gt. 0.0_dp) then
                if (sqrt(sum(v**2)) .gt. v_esc) then
                   !write(*,*) 'escaped ', E_0
                   sum_escape = sum_escape + 1
                   exit
                else
                   !write(*,*) 'reflected ', E_0
                   v(:) = v(:) - (2.0_dp*sum(v*x)/r**2)*x(:)
                   CYCLE
                endif
             endif
#endif
             
             ! particle returns below lb
             if (r .le. r0) then
!!$                if (E_0 .gt. 0.0_dp) then
!!$                   write(*,*) "shouldn't be returning"
!!$                endif
                sum_return = sum_return + 1
                exit
             endif

             !
             call increment_sums(x,v,r,xs,rs)

          enddo

          !
          if (step .ge. MAX_STEPS) then
             write(*,*) "too long"
          endif

          !
          !E_final = 0.5_dp*sum(v**2)/vt0**2 - lam0*r0/r

          E_final = 0.5_dp*sum(v**2) &
               - w_orbit*( ((x(1)+beta*R_orbit)*v(2)-x(2)*v(1)) &
               + w_orbit*(0.5_dp*((x(1)+beta*R_orbit)**2+x(2)**2) &
               + R_orbit**3*(alpha/r + beta/rs) ) )

          E_error = (E_final-E_0)/E_0

          !
          if (ABS(E_error) .gt. 1d-6) then
             !write(*,'(3ES12.4,F8.2)') E_0/vt0**2, E_final/vt0**2, E_error, r/r_planet
             E_error_count = E_error_count + 1
          endif

       enddo

       ! update weighted sums
       call add_sums_to_results(w_vdf(i))
       n_escape = n_escape + real(sum_escape, dp)*w_vdf(i)
       n_return = n_return + real(sum_return, dp)*w_vdf(i)
       n_check  = n_check  +  real(sum_check, dp)*w_vdf(i)
       n_ionize = n_ionize + real(sum_ionize, dp)*w_vdf(i)
       tavg_ion = tavg_ion + real(sum_tion,dp)*w_vdf(i)

    enddo

!!$    call scale_results()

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
    write(*,*) ""
    write(*,'(A20,ES14.3)') "tavg_ion", tavg_ion/n_ionize
    write(*,*) ""


  end subroutine sim_particles




end program xpmc_mpi
