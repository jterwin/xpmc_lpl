!
!> \brief program to simulate exoplanet carona (using mpi)
!
program xpmc_mpi

  use constants, only: dp
  use params, only: N_particles, dt, F_ion, F_lya
  use fascis, only: nstep_vdf, x_vdf, r_vdf, w_vdf, sim_particles

  use alea, only: init_alea
  use regnum, only: init_regnum, scale_results, write_results, read_results
  use photo_ionization, only: update_photo_ionization, write_photo_ionization
  use photo_pressure, only: update_photo_pressure, write_photo_pressure
  use mpi

  implicit none


  integer :: i, ni
  logical :: all_views
  character(len=7) itername
  
  integer :: niters
  character(len=128) :: infile, outfile
  
  integer :: ierr, taskid, numtasks

  NAMELIST /run_inputs/ N_particles, dt, niters, F_ion, F_lya, x_vdf, infile, outfile

  !
  ! get MPI information
  !
  
  call MPI_INIT( ierr )
  call MPI_COMM_RANK( MPI_COMM_WORLD, taskid, ierr )
  call MPI_COMM_SIZE( MPI_COMM_WORLD, numtasks, ierr )
  write(*,*) "starting on ", taskid, " of ", numtasks


  !
  ! load from 'inputs.txt'
  !
  
  write(*,'(A)') ""
  write(*,'(A)') "read inputs.txt"

  ! defaults
  x_vdf(:) = -1.0_dp
  infile = "tommi"
  outfile = "restart.h5"
  niters = 1
  
  open(unit=8,file="inputs.txt", status='OLD', recl=80, delim='APOSTROPHE')
  read(unit=8,nml=run_inputs)
  close(unit=8)

  ! interpret x_vdf
  nstep_vdf = count(x_vdf >= 0.0_dp)
  if (nstep_vdf > 1) then
     forall(i=1:nstep_vdf) r_vdf(i) = 1.0_dp-0.5_dp*exp(-0.5_dp*x_vdf(i)**2)*(x_vdf(i)**2+2.0_dp)
     r_vdf(nstep_vdf+1) = 1.0_dp
  else
     nstep_vdf = 1
     r_vdf(1) = 0.0_dp
     r_vdf(2) = 1.0_dp
  endif
  forall(i=1:nstep_vdf) w_vdf(i) = r_vdf(i+1)-r_vdf(i)

  !
  call init_alea(taskid)
  call init_regnum()

  if (taskid == 0) then

     !
     call print_stuff_init()

     !
     call read_results(infile)
     call update_photo_ionization()
     call update_photo_pressure()

     !
     call init_hdf_file(outfile)
     all_views = .false.
     call write_results(outfile, 'init', all_views)
     call write_photo_ionization(outfile, 'init')
     call write_photo_pressure(outfile, 'init')

  endif


  ! send arrays to all nodes
  call MPI_BARRIER( MPI_COMM_WORLD, ierr )
  call my_bcast()

  
  ! do intermediate iterations
  all_views = .false.
  do ni = 1, niters

     write(*,'(A,I2,A,I0,A)') "on id = ", taskid,", doing iteration ", ni, ":"
     
     !
     call sim_particles(all_views)

     !
     call MPI_BARRIER( MPI_COMM_WORLD, ierr )
     call my_reduce()
     
     !
     if (taskid == 0) then
        call scale_results(all_views)
        call update_photo_ionization()
        call update_photo_pressure()
     end if

     ! send arrays to all nodes
     call MPI_BARRIER( MPI_COMM_WORLD, ierr )
     call my_bcast()
  
     !
     if (taskid == 0) then
        write(itername,'(A,I0.2)') "iter_", ni
        call write_results(outfile, itername, all_views)
        call write_photo_ionization(outfile, itername)
        call write_photo_pressure(outfile, itername)
     end if

  end do

  !
  ! do final iteration
  !
  
  write(*,'(A)') ""
  write(*,'(A)') "final iteration"
  
  !
  all_views = .true.
  call sim_particles(all_views)
  
  !
  call MPI_BARRIER( MPI_COMM_WORLD, ierr )
  call my_reduce()
  
  !
  if (taskid == 0) then
     call scale_results(all_views)
     
     call update_photo_ionization()
     call update_photo_pressure()
  end if
  
  !
  if (taskid == 0) then
     call write_results(outfile, 'final', all_views)
     call write_photo_ionization(outfile, 'final')
     call write_photo_pressure(outfile, 'final')
  endif
  
  !
  write(*,*) "all done"
  call MPI_FINALIZE(ierr)

contains

  !>
  subroutine print_stuff_init()

    use constants, only: pi
    use params, only: vt0, lam0, H0, r0, n0, R_star, R_planet, R_orbit
    use regnum, only: plrtp_delr, plrtp_deltheta, plrtp_delphi

    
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

    use hdf5_utils

    character(len=*), intent(in) :: filename
    integer(HID_T) :: file_id

    character(len=8) :: date
    character(len=10) :: time
    
    write(*,'(A)') "initializing hdf file: " // trim(filename)
    
    !
    call hdf_open_file(file_id, trim(filename), STATUS='REPLACE')

    ! write parameters
    call date_and_time(DATE=date, TIME=time)
    call hdf_write_attribute(file_id, "", "date", date)
    call hdf_write_attribute(file_id, "", "start time", time)
#if defined(GITVERSION)
    call hdf_write_attribute(file_id, "", "Code Version", GITVERSION)
#endif
    
!!$    call hdf_write_attribute(file_id, "", "N_particles", N_particles)
!!$    call hdf_write_attribute(file_id, "", "dt", dt)
!!$    call hdf_write_attribute(file_id, "", "F_ion", F_ion)
!!$    
!!$    call hdf_write_attribute(file_id, "", "R_planet", R_planet)
!!$    call hdf_write_attribute(file_id, "", "R_star", R_star)
!!$    call hdf_write_attribute(file_id, "", "R_orbit", R_orbit)
!!$    call hdf_write_attribute(file_id, "", "w_orbit", w_orbit)
!!$    call hdf_write_attribute(file_id, "", "vt0", vt0)

    !
    call hdf_close_file(file_id)
    
  end subroutine init_hdf_file


  !>  \brief send all force information from host to all processes
  subroutine my_bcast()

    use regnum, only: stsec_nr, stsec_ntheta, stsec_nphi, stsec_nv
    use photo_ionization, only: phion_t_ion_thin, phion_t_ion, phion_dp_ion  !, phion_flux, phion_coln
    use photo_pressure, only: phpres_beta, phpres_beta_thin

    integer :: root
    integer :: ncells, ncells_v
    
    root = 0
    
    ncells = stsec_nr*stsec_ntheta*stsec_nphi
    ncells_v = ncells*stsec_nv

    !write(*,*) taskid, phion_t_ion_thin
    
    call MPI_Bcast(phion_t_ion_thin,  1, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(phion_t_ion,  ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(phion_dp_ion, ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    !call MPI_Bcast(phion_flux,   ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    !call MPI_Bcast(phion_coln,   ncells, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    
    call MPI_Bcast(phpres_beta,      ncells_v, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)
    call MPI_Bcast(phpres_beta_thin, stsec_nv, MPI_DOUBLE_PRECISION, root, MPI_COMM_WORLD, ierr)

    !write(*,*) taskid, phion_t_ion_thin

  end subroutine my_bcast




  !>  \brief average all results from processes to host process
  subroutine my_reduce()

    use regnum, only: plrtp_nr, plrtp_ntheta, plrtp_nphi, plrtp_n, plrtp_v, plrtp_v2, &
         stsec_nr, stsec_ntheta, stsec_nphi, stsec_nv, stsec_n, stsec_nvx, &
         plxyz_nx, plxyz_ny, plxyz_nz, plxyz_colnxy, plxyz_colnyz, plxyz_colnxz, &
         staryz_ny, staryz_nz, staryz_nv, staryz_coln, staryz_colnv, &
         startran_ny, startran_nz, startran_nv, startran_ntrans, startran_coln, startran_colnv

    real(dp) :: plrtp2_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)
    real(dp) :: plrtp2_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)
    real(dp) :: plrtp2_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)

    real(dp) :: stsec2_n(stsec_nr, stsec_ntheta, stsec_nphi)
    real(dp) :: stsec2_nvx(stsec_nv, stsec_nr, stsec_nphi, stsec_nphi)

    real(dp) :: plxyz2_colnxy(plxyz_nx,plxyz_ny)
    real(dp) :: plxyz2_colnyz(plxyz_ny,plxyz_nz)
    real(dp) :: plxyz2_colnxz(plxyz_nx,plxyz_nz)

    real(dp) :: staryz2_coln(staryz_ny, staryz_nz)
    real(dp) :: staryz2_colnv(staryz_nv, staryz_ny, staryz_nz)

    real(dp) :: startran2_coln(startran_ny, startran_nz, startran_ntrans)
    real(dp) :: startran2_colnv(startran_nv, startran_ny, startran_nz, startran_ntrans)

    !
    integer :: ncells, ncells_v

    
    ! plrtp
    ncells = plrtp_nr*plrtp_ntheta*plrtp_nphi
    call mpi_reduce( plrtp_n,  plrtp2_n,   ncells, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce( plrtp_v,  plrtp2_v, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(plrtp_v2, plrtp2_v2, ncells*3, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)

    ! stsec
    ncells = stsec_nr*stsec_ntheta*stsec_nphi
    ncells_v = ncells*stsec_nv
    call mpi_reduce(  stsec_n,   stsec2_n,   ncells, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(stsec_nvx, stsec2_nvx, ncells_v, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)

    ! plxyz
    call mpi_reduce(plxyz_colnxy, plxyz2_colnxy, plxyz_nx*plxyz_ny, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(plxyz_colnyz, plxyz2_colnyz, plxyz_ny*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(plxyz_colnxz, plxyz2_colnxz, plxyz_nx*plxyz_nz, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)

    ! staryz
    ncells = staryz_ny*staryz_nz
    ncells_v = ncells*staryz_nv
    call mpi_reduce( staryz_coln,  staryz2_coln,   ncells, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(staryz_colnv, staryz2_colnv, ncells_v, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)

    ! startran
    ncells = startran_ny*startran_nz*startran_ntrans
    ncells_v = ncells*startran_nv
    call mpi_reduce( startran_coln,  startran2_coln,   ncells, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    call mpi_reduce(startran_colnv, startran2_colnv, ncells_v, MPI_DOUBLE_PRECISION, MPI_sum, 0, MPI_COMM_WORLD, ierr)
    

    ! compute the average
    if (taskid == 0) then
       plrtp_n   = plrtp2_n/numtasks
       plrtp_v   = plrtp2_v/numtasks
       plrtp_v2  = plrtp2_v2/numtasks
       
       stsec_n  = stsec2_n/numtasks
       stsec_nvx = stsec2_nvx/numtasks
       
       plxyz_colnxy = plxyz2_colnxy/numtasks
       plxyz_colnyz = plxyz2_colnyz/numtasks
       plxyz_colnxz = plxyz2_colnxz/numtasks

       staryz_coln = staryz2_coln/numtasks
       staryz_colnv = staryz2_colnv/numtasks

       startran_coln = startran2_coln/numtasks
       startran_colnv = startran2_colnv/numtasks
    endif

    call MPI_BARRIER( MPI_COMM_WORLD, ierr )

  end subroutine my_reduce




end program xpmc_mpi
