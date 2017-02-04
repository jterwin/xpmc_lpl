!
!>  \brief routines to histograms and tabulation
!
!>  \todo
!>   - adapt staryz_colnv(nv) to staryz_colnvx(ny,nz,nv)
!>     - adapt staryz_colnv with position along sun to create multiple views (possibly in a structure)
!>   - use preprocessor directives to control grid refinements (test, production)
!
module regnum

  use constants, only: dp, pi
  use params, only: r0, rt, r_planet, r_star, r_orbit, vt0

  !use params

  implicit none

  !>  \defgroup plrtp Planet views in r,theta,phi coordinates
  !>  \{

  ! spherical cell grid properties
  integer, parameter :: plrtp_nr = 40       !< cells in r
  integer, parameter :: plrtp_ntheta = 19   !< cells in theta
  integer, parameter :: plrtp_nphi = 36     !< cells in phi
!  integer, parameter :: nr = 200, ntheta = 73, nphi = 144

  real(dp), parameter :: plrtp_delr = (rt-r0)/plrtp_nr
  real(dp), parameter :: plrtp_deltheta = pi/plrtp_ntheta
  real(dp), parameter :: plrtp_delphi = 2.0_dp*pi/plrtp_nphi

  ! averages
  integer  :: plrtp_sums_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)      !< counts for density
  real(dp) :: plrtp_sums_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)    !< counts for v
  real(dp) :: plrtp_sums_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)   !< counts for v2

  real(dp) :: plrtp_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)      !< MC result for density
  real(dp) :: plrtp_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)    !< MC result for velocity
  real(dp) :: plrtp_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)   !< MC result for v^2
  real(dp) :: plrtp_t(plrtp_nr,plrtp_ntheta,plrtp_nphi,4)    !< MC result for temperature


  ! velocity histograms by cell
  integer, parameter :: plrtp_nvs = 40

  real(dp), parameter :: plrtp_vsmax = 10.0_dp*vt0
  real(dp), parameter :: plrtp_vsmin = -10.0_dp*vt0
  real(dp), parameter :: plrtp_delvs = (plrtp_vsmax-plrtp_vsmin)/plrtp_nvs

  integer :: plrtp_sums_vs(plrtp_nr,plrtp_ntheta,plrtp_nphi,plrtp_nvs)   !< counts for vs histogram in spherical cells 
  real(dp) :: plrtp_vs(plrtp_nr,plrtp_ntheta,plrtp_nphi,plrtp_nvs)       !< MC result for vs histogram in spherical cells 

!!$  integer :: sums_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !integer :: sums_hist_v(nv, nv, nv, nr,ntheta,nphi)
!!$
!!$  real(dp) :: res_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !real(dp) :: res_hist_v(nv, nv, nr,ntheta,nphi)

  !>  \}

  
  !>  \defgroup plxyz Planet views in xyz coordinates
  !>  \{
  ! column grid properties
  integer, parameter :: plxyz_nx = 500
  integer, parameter :: plxyz_ny = 200
  integer, parameter :: plxyz_nz = 200

  real(dp), parameter :: plxyz_xmin = -3.5_dp*R_orbit
  real(dp), parameter :: plxyz_xmax = 1.5_dp*R_orbit
  real(dp), parameter :: plxyz_ymin = -R_orbit
  real(dp), parameter :: plxyz_ymax = R_orbit
  real(dp), parameter :: plxyz_zmin = -R_orbit
  real(dp), parameter :: plxyz_zmax = R_orbit

  real(dp), parameter :: plxyz_delx = (plxyz_xmax-plxyz_xmin)/plxyz_nx
  real(dp), parameter :: plxyz_dely = (plxyz_ymax-plxyz_ymin)/plxyz_ny
  real(dp), parameter :: plxyz_delz = (plxyz_zmax-plxyz_zmin)/plxyz_nz

  integer :: plxyz_sums_colnxy(plxyz_nx,plxyz_ny)   !< counts for column density in xy
  real(dp) :: plxyz_colnxy(plxyz_nx,plxyz_ny)   !< MC result for column density in xy

  integer :: plxyz_sums_colnyz(plxyz_ny,plxyz_nz)   !< counts for column density in xz
  real(dp) :: plxyz_colnyz(plxyz_ny,plxyz_nz)   !< MC result for column density in xz

  integer :: plxyz_sums_colnxz(plxyz_nx,plxyz_nz)   !< counts for column density in xz
  real(dp) :: plxyz_colnxz(plxyz_nx,plxyz_nz)   !< MC result for column density in xz
  
  !> \}



  !>  \defgroup staryz Star views in yz coordinates (ie stellar transit)
  !>  \{
  integer, parameter :: staryz_ny = 200
  integer, parameter :: staryz_nz = 200

  real(dp), parameter :: staryz_ymin = -R_star
  real(dp), parameter :: staryz_ymax = R_star
  real(dp), parameter :: staryz_zmin = -R_star
  real(dp), parameter :: staryz_zmax = R_star
  
  real(dp), parameter :: staryz_dely = (staryz_ymax-staryz_ymin)/staryz_ny
  real(dp), parameter :: staryz_delz = (staryz_zmax-staryz_zmin)/staryz_nz

  integer, parameter :: staryz_nv = 40
  real(dp), parameter :: staryz_vmax = 10.0_dp*vt0
  real(dp), parameter :: staryz_vmin = -10.0_dp*vt0
  real(dp), parameter :: staryz_delv = (staryz_vmax-staryz_vmin)/staryz_nv

  !integer :: staryz_sums_coln(staryz_ny, staryz_nz)
  !integer :: staryz_coln(staryz_ny, staryz_nz)
  
  integer :: staryz_sums_colnv(staryz_nv)   !< counts for vx histogram (for entire disc)
  real(dp) :: staryz_colnv(staryz_nv)   !< MC result for vx histogram (for entire disc)

!!$  integer, parameter :: nxs = 20
!!$  integer ::  sums_hist2_vs(nxs, nxs, nv)
!!$  real(dp) :: res_hist2_vs(nxs, nxs, nv)
  
  !> \}



contains

  !
  !>  \brief just prints out some values
  !
  subroutine init_regnum()

    use params, only: dt

    call zero_sums()
    call zero_results()

    write(*,*) ""
    write(*,*) " vt*dt/dr = ", vt0*dt/(plrtp_delr)
    write(*,*) " vt*dt/(r*dtheta) = ", vt0*dt/(r0*plrtp_deltheta)
    write(*,*) " vt*dt/(r*sin(theta)*dphi) = ", vt0*dt/(r0*sin(plrtp_deltheta)*plrtp_delphi)

    write(*,*) plxyz_xmin, plxyz_xmax
    write(*,*) plxyz_ymin, plxyz_ymax
    write(*,*) plxyz_zmin, plxyz_zmax


  end subroutine init_regnum


!!$ ****************************************************************************
!!$
!!$                                sums/results
!!$
!!$ ****************************************************************************
  
  !
  !>  \brief updates sum arrays, done every step
  !
  subroutine increment_sums(x,v,r,xs,rs)

    !use params, ONLY: r0, rt, r_planet, r_star
    use subs, only: Vxyz_to_Vrtp

    real(dp), intent(inout) :: x(3)    !< position relative to the planet
    real(dp), intent(inout) :: v(3)    !< velocity
    real(dp), intent(inout) :: r       !< radius
    real(dp), intent(inout) :: xs(3)   !< position relative to sun
    real(dp), intent(inout) :: rs      !< radius from the sun
    
    integer :: indr, indt, indp
    integer :: indx, indy, indz
    integer :: indv
!!$    integer :: ii,indvs(3)
    real(dp) :: vtemp(3), rho


    if (r .gt. r0 .and. r .lt. rt) then

       call locate_cell_index(x,r,indr,indt,indp)

       ! cell sums
       vtemp = Vxyz_to_Vrtp(v,x)
       plrtp_sums_n(indr,indt,indp)    = plrtp_sums_n(indr,indt,indp) + 1
       plrtp_sums_v(indr,indt,indp,:)  = plrtp_sums_v(indr,indt,indp,:) + vtemp
       plrtp_sums_v2(indr,indt,indp,:) = plrtp_sums_v2(indr,indt,indp,:) + vtemp**2

       ! velocity histograms
       indv = ceiling((dot_product(v,xs)/rs-plrtp_vsmin)/plrtp_delvs)
       if (indv .ge. 1 .and. indv .le. plrtp_nvs) then
          plrtp_sums_vs(indr,indt,indp,indv) = plrtp_sums_vs(indr,indt,indp,indv) + 1
       endif
!!$       if (ALL(abs(vtemp(:)) .le. vmax)) then
!!$          FORALL(ii=1:3) indvs(ii) = ceiling((vtemp(ii)+vmax)/delv)
!!$          FORALL(ii=1:3) sums_hist_vi(indr,indt,indp, ii,indvs(ii)) = &
!!$               sums_hist_vi(indr,indt,indp, ii,indvs(ii)) + 1
!!$          !sums_hist_v(indvs(1),indvs(2),indvs(3), indr,indt,indp) = &
!!$          !     sums_hist_v(indv(1),indv(2),indv(3), indr,indt,indp) + 1
!!$       endif

    endif

    ! column sums
    indx = ceiling((x(1)-plxyz_xmin)/plxyz_delx)
    indy = ceiling((x(2)-plxyz_ymin)/plxyz_dely)
    indz = ceiling((x(3)-plxyz_zmin)/plxyz_delz)
    if (x(1) .gt. plxyz_xmin .and. x(1) .lt. plxyz_xmax .and. x(2) .gt. plxyz_ymin .and. x(2) .lt. plxyz_ymax) then
       plxyz_sums_colnxy(indx,indy) = plxyz_sums_colnxy(indx,indy) + 1
    endif
    if (x(2) .gt. plxyz_ymin .and. x(2) .lt. plxyz_ymax .and. x(3) .gt. plxyz_zmin .and. x(3) .lt. plxyz_zmax) then
       plxyz_sums_colnyz(indy,indz) = plxyz_sums_colnyz(indy,indz) + 1
!!$       indv = ceiling((v(1)-vmin)/delv)
!!$       if (indv .ge. 1 .and. indv .le. nv) then
!!$          sums_hist_vx(indv) = sums_hist_vx(indv) + 1
!!$       endif
    endif
    if (x(1) .gt. plxyz_xmin .and. x(1) .lt. plxyz_xmax .and. x(3) .gt. plxyz_zmin .and. x(3) .lt. plxyz_zmax) then
       plxyz_sums_colnxz(indx,indz) = plxyz_sums_colnxz(indx,indz) + 1
    endif
    

    ! line of sight veloxity histogram
    rho = sqrt(x(2)**2+x(3)**2)
    if (rho .gt. r_planet .and. rho .lt. r_star) then
       indv = ceiling((v(1)-staryz_vmin)/staryz_delv)
       ! change if to ( staryz_nv < v(1) < staryz_nv )
       if (indv .ge. 1 .and. indv .le. staryz_nv) then
          staryz_sums_colnv(indv) = staryz_sums_colnv(indv) + 1
       endif
    endif

  end subroutine increment_sums


  !
  !>  \brief adds the sums to results (for weight vdf)
  !
  subroutine add_sums_to_results(weight)

    real(dp), intent(in) :: weight

    plrtp_n(:,:,:) = plrtp_n(:,:,:) + real(plrtp_sums_n(:,:,:),dp)*weight
    plrtp_v(:,:,:,:) = plrtp_v(:,:,:,:) + plrtp_sums_v(:,:,:,:)*weight
    plrtp_v2(:,:,:,:) = plrtp_v2(:,:,:,:) + plrtp_sums_v2(:,:,:,:)*weight
    plrtp_vs(:,:,:,:) = plrtp_vs(:,:,:,:) + real(plrtp_sums_vs(:,:,:,:), dp)*weight
    
    plxyz_colnxy(:,:) = plxyz_colnxy(:,:) + plxyz_sums_colnxy(:,:)*weight
    plxyz_colnyz(:,:) = plxyz_colnyz(:,:) + plxyz_sums_colnyz(:,:)*weight
    plxyz_colnxz(:,:) = plxyz_colnxz(:,:) + plxyz_sums_colnxz(:,:)*weight

!!$    res_hist_vi(:,:, :,:,:)  = res_hist_vi(:,:, :,:,:)  + DBLE(sums_hist_vi(:,:, :,:,:))*weight
!!$    !res_hist_v(:,:,:, :,:,:) = res_hist_v(:,:,:, :,:,:) + DBLE(sums_hist_v(:,:,:, :,:,:))*weight
    
    staryz_colnv(:) = staryz_colnv(:) + real(staryz_sums_colnv, dp)*weight

  end subroutine add_sums_to_results


  !
  !>  \brief scales the sums to MC results based on number of particle and time steps
  !
  !>  \f[ F = \frac{1}{\sqrt{2\pi}} n_0 v_{t0} \f]
  !>  \f[ W = \left( 4 \pi r_0^2 F dt \right)/N_{particles} \f]
  subroutine scale_results()

    use constants, only: pi, amu, rkb
    use params, only: n0, dt, n_particles

    real(dp) :: F, W
    real(dp) :: cell_rb(0:plrtp_nr)
    real(dp) :: cell_volume(plrtp_nr,plrtp_ntheta,plrtp_nphi)
    integer :: ir,it,ip
    integer :: ii

    !
    F = n0*vt0/sqrt(2.0_dp*pi)
    W = F*4*pi*r0**2*dt/N_particles
    !write(*,*) F,W

    !
    do ir = 0, plrtp_nr
       cell_rb(ir) = r0 + real(ir,dp)*plrtp_delr
    enddo
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
             cell_volume(ir,it,ip) = (cell_rb(ir)**3-cell_rb(ir-1)**3)*&
                  (cos(real(it-1,dp)*plrtp_deltheta)-cos(real(it,dp)*plrtp_deltheta))*plrtp_delphi/3.0_dp
          enddo
       enddo
    enddo
    !write(*,*) minval(cell_volume), maxval(cell_volume)

    ! use sums to compute n, T, v
    do ii = 1,3
       where (plrtp_n > 0.0_dp)
          plrtp_v(:,:,:,ii)  = plrtp_v(:,:,:,ii)/plrtp_n(:,:,:)
          plrtp_v2(:,:,:,ii) = plrtp_v2(:,:,:,ii)/plrtp_n(:,:,:)
          plrtp_t(:,:,:,ii)  = (plrtp_v2(:,:,:,ii) - plrtp_v(:,:,:,ii)**2)*amu/rkb
       elsewhere
          plrtp_v(:,:,:,ii) = 0.0_dp
          plrtp_v2(:,:,:,ii) = 0.0_dp
          plrtp_t(:,:,:,ii) = 0.0_dp
       endwhere
    enddo
    plrtp_t(:,:,:,4) = sum(plrtp_t(:,:,:,1:3),dim=4)/3.0_dp
    plrtp_n(:,:,:) = plrtp_n(:,:,:) / cell_volume(:,:,:) * W
    !write(*,'(1000ES10.3)') plrtp_n(:,1,1)
    !write(*,'(1000ES10.3)') plrtp_t(4,:,1,1)

    ! scale velocity histogram (todo, remove normalization->scale by W)
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
             if (sum(plrtp_vs(ir,it,ip,:)) .gt. 0.0_dp) then
                plrtp_vs(ir,it,ip,:) = plrtp_vs(ir,it,ip,:)/sum(plrtp_vs(ir,it,ip,:))
             endif
          enddo
       enddo
    enddo

    
    ! staryz
    plxyz_colnxy(:,:) = plxyz_colnxy(:,:) * (W/plxyz_delx/plxyz_dely)
    plxyz_colnyz(:,:) = plxyz_colnyz(:,:) * (W/plxyz_dely/plxyz_delz)
    plxyz_colnxz(:,:) = plxyz_colnxz(:,:) * (W/plxyz_delx/plxyz_delz)


    ! staryz (todo, remove normalization->scale by W)
    staryz_colnv(:) = staryz_colnv(:)/sum(staryz_colnv(:))

!!$    ! scale velocity histogram to be normalized
!!$    do ir = 1,nr
!!$       do it = 1,ntheta
!!$          do ip = 1,nphi
!!$             do ii = 1,3
!!$                res_hist_vi(ir,it,ip,ii,:) = res_hist_vi(ir,it,ip,ii,:) & 
!!$                     / (sum(res_hist_vi(ir,it,ip,ii,:))*delv)
!!$             enddo
!!$!             res_hist_v(:,:,:, ir,it,ip) = res_hist_v(:,:,:, ir,it,ip) &
!!$!                  / (sum(res_hist_v(:,:,:, ir,it,ip))*delv**3)
!!$          enddo
!!$       enddo
!!$    enddo

  end subroutine scale_results










  

!!$ ****************************************************************************
!!$
!!$                             read/write results
!!$
!!$ ****************************************************************************


  !
  !>  \brief read in results from file (for initial profile)
  !
  subroutine read_results(filename, groupname)
    
    character(len=*), intent(in) :: filename   !< the file name
    character(len=*), intent(in), optional :: groupname   !< the subgroup name (in case of hdf5 file)

    integer :: len

    len = len_trim(filename)

    write(*,*) ""
    if (filename == 'tommi') then

       !! read in 1d solution from tommi
       write(*,*) "read 1d solution from tommi"
       call init_from_tommi()
       
    else if (filename((len-2):len) == ".h5") then

       write(*,*) "reading from hdf file"
       stop
       if (present(groupname)) then
          call read_results_hdf(filename, groupname)
       else

          call read_results_hdf(filename)
       end if

    else if (filename((len-3):len) == ".txt") then

       write(*,*) "reading from txt file"
       call read_results_txt()
    end if
    
  end subroutine read_results


  !
  !>  \brief write results to a file
  !
    subroutine write_results(filename, groupname)
    
    character(len=*), intent(in) :: filename   !< the filename
    character(len=*), intent(in), optional :: groupname   !< the subgroup (in case of hdf5 file)

    integer :: len

    len = len_trim(filename)
    !write(*,*) "len = ", len
    !write(*,*) filename
    
    if (filename((len-2):len) == ".h5") then

       if (present(groupname)) then
          call write_results_hdf(filename, groupname)
       else

          call write_results_hdf(filename)
       end if

    else if (filename((len-3):len) == ".txt") then

       write(*,*) "writing to txt file"
       call write_results_txt()
    end if
    
  end subroutine write_results


  !
  !>  \brief init density and temperature from tommi solution
  !>  \todo use interp function instead of polint
  !
  subroutine init_from_tommi()

    use ExtFiles, only: Sol1Dstruct, ReadTommiSol
    use subs, only: locate, polint
    
    type(Sol1Dstruct) :: tommisol
    
    real(dp) :: cell_rb(0:plrtp_nr), x, y, dy
    integer :: ir, j, m
    

    !
    call zero_sums()
    call zero_results()
    do ir = 0, plrtp_nr
       cell_rb(ir) = r0 + real(ir,dp)*plrtp_delr
    enddo
    call ReadTommiSol(tommisol)

    !
    do ir = 1, plrtp_nr
       x = cell_rb(ir-1)/r_planet
       
       if (x <= tommisol%r(tommisol%nlev)) then
          j = locate(tommisol%r, x)
          !y = tommisol%n_H(m)
          m = min(max(j-2,1), tommisol%nlev-3)
          call polint(tommisol%r(m:m+3), tommisol%n_H(m:m+3), x, y, dy)
          plrtp_n(ir,:,:) = y
          call polint(tommisol%r(m:m+3), tommisol%T(m:m+3), x, y, dy)
          plrtp_t(ir,:,:,:) = y
          !write(*,'(F7.2,I5,F7.2,ES14.3)') x, m, tommisol%r(m), y
       else
          y = tommisol%n_H(tommisol%nlev)*(tommisol%r(tommisol%nlev)/x)**2
          plrtp_n(ir,:,:) = y
          y = tommisol%T(tommisol%nlev)*(tommisol%r(tommisol%nlev)/x)
          plrtp_t(ir,:,:,:) = y
          !write(*,'(F7.2,I5,F7.2,ES14.3)') x, tommisol%nlev, tommisol%r(m), y
       end if

    end do    

  end subroutine init_from_tommi

  
  !
  !>  \brief writes result to an hdf5 file
  !
  subroutine write_results_hdf(filename, groupname)

    use hdf5
    
    character(len=*), intent(in) :: filename   !< the filename
    character(len=*), intent(in), optional :: groupname   !< the subgroup name

    integer(HID_T) :: file_id, group_id, dset_id, dspace_id, attr_id
    integer(HSIZE_T) :: dims(4)
    integer :: rank
    logical :: link_exists
    integer :: hdferr

    real(dp) :: r(plrtp_nr), theta(plrtp_ntheta), phi(plrtp_nphi)
    real(dp) :: x(plxyz_nx), y(plxyz_ny), z(plxyz_nz)
    real(dp) :: v
    integer :: ir, it, ip, ix, iy, iz, iv

    iv = 10
    v=10

    
    call H5open_f(hdferr)
    write(*,*) "writing to hdf file"
    write(*,*) filename

    
    ! open file
    call H5Fcreate_F(filename, H5F_ACC_TRUNC_F, file_id, hdferr)

    ! open group
    if (present(groupname)) then
       call h5lexists_f(file_id, groupname, link_exists, hdferr)
       if (link_exists) then
          call H5Gopen_f(file_id, groupname, group_id, hdferr)
       else
          call H5Gcreate_f(file_id, groupname, group_id, hdferr)
       endif
    else
       call H5Gopen_f(file_id, "/", group_id, hdferr)
    end if
    if (hdferr < 0) then
       write(*,*) "write_results_hdf: problem opening group"
       stop
    end if

    ! write parameters
    call H5Screate_f(H5S_SCALAR_f, dspace_id, hdferr);
    rank = 1
    dims(1:rank) = (/ 1 /)
    call H5Acreate_f(group_id, "R_planet", H5T_NATIVE_DOUBLE, dspace_id, attr_id, hdferr);
    call H5Awrite_f(attr_id, H5T_NATIVE_DOUBLE, R_planet, dims(1:rank), hdferr);
    call H5Acreate_f(group_id, "R_star", H5T_NATIVE_DOUBLE, dspace_id, attr_id, hdferr);
    call H5Awrite_f(attr_id, H5T_NATIVE_DOUBLE, R_star, dims(1:rank), hdferr);
    call H5Acreate_f(group_id, "R_orbit", H5T_NATIVE_DOUBLE, dspace_id, attr_id, hdferr);
    call H5Awrite_f(attr_id, H5T_NATIVE_DOUBLE, R_orbit, dims(1:rank), hdferr);

    
    ! write r
    do ir = 1, plrtp_nr
       r(ir) = r0 + real(ir-1)*plrtp_delr
    enddo
    rank = 1
    dims(1:rank) = (/ plrtp_nr /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_r", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, r, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write theta
    do it = 1, plrtp_ntheta
       theta(it) = (real(it,dp)-0.5_dp)*plrtp_deltheta
    enddo
    rank = 1
    dims(1:rank) = (/ plrtp_ntheta /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_theta", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, theta, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write phi
    do ip = 1, plrtp_nphi
       phi(ip) = (real(ip,dp)-0.5_dp)*plrtp_delphi
    enddo
    rank = 1
    dims(1:rank) = (/ plrtp_nphi /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_phi", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, phi, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)
    
    ! write plrtp_n
    rank = 3
    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_n", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plrtp_n, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write plrtp_v
    rank = 4
    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi, 3 /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_v", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plrtp_v, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write plrtp_t
    rank = 4
    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi, 4 /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plrtp_t", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plrtp_t, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write vs (todo)
    ! write plrtp_vs (todo)
    

    
    ! write x
    do ix = 1, plxyz_nx
       x(ix) = plxyz_xmin + real(ix-1)*plxyz_delx
    enddo
    rank = 1
    dims(1:rank) = (/ plxyz_nx /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_x", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, x, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write y
    do iy = 1, plxyz_ny
       y(iy) = plxyz_ymin + real(iy-1)*plxyz_dely
    enddo
    rank = 1
    dims(1:rank) = (/ plxyz_ny /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_y", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, y, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write z
    do iz = 1, plxyz_nz
       z(iz) = plxyz_zmin + real(iz-1)*plxyz_delz
    enddo
    rank = 1
    dims(1:rank) = (/ plxyz_nz /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_z", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, z, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)
    
    ! write plxyz_colnxy
    rank = 2
    dims(1:rank) = (/ plxyz_nx, plxyz_ny /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_colnxy", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plxyz_colnxy, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write plxyz_colnyz
    rank = 2
    dims(1:rank) = (/ plxyz_ny, plxyz_nz /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_colnyz", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plxyz_colnyz, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)

    ! write plxyz_colnxz
    rank = 2
    dims(1:rank) = (/ plxyz_nx, plxyz_nz /)
    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
    call H5Dcreate_f(group_id, "plxyz_colnxz", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, plxyz_colnxz, dims(1:rank), hdferr)
    call H5Dclose_f(dset_id, hdferr)


    ! write staryz (todo)
    
    
    ! Close FORTRAN interface.
    call H5Gclose_f(group_id, hdferr)
    call H5Fclose_f(file_id, hdferr)

    !call H5close_f(hdferr)

  end subroutine write_results_hdf

  
  !
  !>  \brief read results from an hdf5 file
  !
  !>  \todo fill in
  !
  subroutine read_results_hdf(filename, groupname)

    character(len=*), intent(in) :: filename
    character(len=*), optional, intent(in) :: groupname


    


  end subroutine read_results_hdf




  !
  !>  \brief write results to a text file
  !
  !>  \todo
  !>   - document the files
  !>   - incorporate groupname
  !>   - c-order vs fortran-order
  !
  subroutine write_results_txt()

    integer :: ir, it, ip
    integer :: ix, iy, iz
    iz=10

    !
    open(unit = 201, file = '../data/results_params.txt')
    write(201,'(3I10)') plrtp_nr, plrtp_ntheta, plrtp_nphi
    write(201,'(2ES15.7)') r0, rt
    write(201,'(3I10)') plxyz_nx, plxyz_ny, plxyz_nz
    write(201,'(6ES15.7)') plxyz_xmin, plxyz_xmax, plxyz_ymin, plxyz_ymax, plxyz_zmin, plxyz_zmax
    write(201,'(I10)') plrtp_nvs
    write(201,'(ES15.7)') plrtp_vsmax 
    close(201)

    !
    open(UNIT=200, file = '../data/results_cell_nut.txt')
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
             write(200,'(11ES15.7)') plrtp_n(ir,it,ip), plrtp_v(ir,it,ip,:), plrtp_v2(ir,it,ip,:), &
                  plrtp_t(ir,it,ip,:)
          enddo
       enddo
    enddo
    close(UNIT=200)

    !
    open(UNIT=210, file = '../data/results_col_xy.txt')
    do ix = 1, plxyz_nx
       do iy = 1, plxyz_ny
          write(210,'(ES15.7)') plxyz_colnxy(ix,iy)
       enddo
    enddo
    close(210)

    !
    open(UNIT=220, file = '../data/results_cell_hist_vs.txt') 
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
             write(220,'(1000ES15.7)') plrtp_vs(ir,it,ip,:)
          enddo
       enddo
    enddo
    close(UNIT=220)

    !
    open(UNIT=221, file = '../data/staryz_vx.txt') 
    write(221,'(1000ES15.7)') staryz_colnv(:)
    close(UNIT=221)

!!$    !
!!$    open(UNIT=203, file = './data/results_cell_hist_vi.txt') 
!!$    do ir = 1,nr
!!$       do it = 1,ntheta
!!$          do ip = 1,nphi
!!$             do ii = 1,3
!!$                write(203,'(1000ES15.7)') res_hist_vi(ir,it,ip,ii,:)
!!$             enddo
!!$          enddo
!!$       enddo
!!$    enddo
!!$    close(UNIT=203)

  end subroutine write_results_txt

  
  !
  !>  \brief read results from a text file
  !
  !>  \todo document better
  !
  subroutine read_results_txt()

    !use params, ONLY: r0, rt

    integer :: ir, it, ip

    integer :: nr_p, ntheta_p, nphi_p, nv_p, nx_p, ny_p, nz_p
    real(dp) :: r0_p, rt_p
    real(dp) :: plxyz_xmin_p, plxyz_xmax_p, plxyz_ymin_p, plxyz_ymax_p, plxyz_zmin_p, plxyz_zmax_p, vmax_p

    logical :: OK

    !
    write(*,*) "reading params"
    open(UNIT = 201, file = './data/results_params.txt')
    read(201,'(3I10)') nr_p, ntheta_p, nphi_p
    read(201,'(2ES15.7)') r0_p, rt_p
    read(201,'(3I10)') nx_p, ny_p, nz_p
    read(201,'(6ES15.7)') plxyz_xmin_p, plxyz_xmax_p, plxyz_ymin_p, plxyz_ymax_p, plxyz_zmin_p, plxyz_zmax_p
    read(201,'(I10)') nv_p
    read(201,'(ES15.7)') vmax_p 
    close(201)

!!$    write(*,*) nr_p, ntheta_p, nphi_p
!!$    write(*,*) r0_p, rt_p
!!$    write(*,*)  nx_p, ny_p, nz_p
!!$    write(*,*) plxyz_xmin_p, plxyz_xmax_p, plxyz_ymin_p, plxyz_ymax_p, plxyz_zmin_p, plxyz_zmax_p
!!$    write(*,*) nv_p
!!$    write(*,*) vmax_p

    inquire( FILE='./data/results_cell_nut.txt', EXIST=OK )
    !write(*,*) OK
    if (plrtp_nr == nr_p .AND. plrtp_ntheta == ntheta_p .AND. plrtp_nphi == nphi_p .AND. OK) then
       write(*,*) "reading previous solution"
       open(UNIT=202, file = './data/results_cell_nut.txt')
       do ir = 1, plrtp_nr
          do it = 1, plrtp_ntheta
             do ip = 1, plrtp_nphi
                read(202,'(11ES15.7)') plrtp_n(ir,it,ip), plrtp_v(ir,it,ip,:), plrtp_v2(ir,it,ip,:), &
                     plrtp_t(ir,it,ip,:)
             enddo
          enddo
       enddo
       close(UNIT=202)
    else
       write(*,*) "stop due to nr or ..."
       plrtp_n(:,:,:) = 0.0_dp
       plrtp_v(:,:,:,:) = 0.0_dp
       plrtp_v2(:,:,:,:) = 0.0_dp
       plrtp_t(:,:,:,:) = 0.0_dp
       !stop
       !call MPI_Abort(MPI_COMM_WORLD, ierr)
    endif

!!$    !
!!$    open(UNIT=203, file = './data/results_cell_hist_vi.txt') 
!!$    do ir = 1,nr
!!$       do it = 1,ntheta
!!$          do ip = 1,nphi
!!$             do ii = 1,3
!!$                write(203,'(1000ES15.7)') res_hist_vi(ir,it,ip,ii,:)
!!$             enddo
!!$          enddo
!!$       enddo
!!$    enddo
!!$    close(UNIT=203)

    inquire( FILE='./data/results_cell_hist_vs.txt', EXIST=OK )
    !write(*,*) OK
    if (plrtp_nvs == nv_p .AND. OK) then
       !
       write(*,*) "reading hist_vs"
       open(UNIT=220, file = './data/results_cell_hist_vs.txt') 
       do ir = 1, plrtp_nr
          do it = 1, plrtp_ntheta
             do ip = 1, plrtp_nphi
                read(220,'(1000ES15.7)') plrtp_vs(ir,it,ip,:)
             enddo
          enddo
       enddo
       close(UNIT=220)
    else
       write(*,*) "stop due to nv or vmax"
       plrtp_vs(:,:,:,:) = 0.0_dp
       !stop
       !call MPI_Abort(MPI_COMM_WORLD, ierr)
    endif

    ! dont need to read in plxyz or staryz view
!!$    !
!!$    inquire( FILE='./data/staryz_colnv.txt', EXIST=OK )
!!$    !write(*,*) OK
!!$    if (nv == nv_p .AND. OK) then
!!$       !
!!$       write(*,*) "reading hist_vx"
!!$       open(UNIT=221, file = './data/staryz_colnv.txt') 
!!$       read(221,'(1000ES15.7)') staryz_colnv(:)
!!$       close(UNIT=221)
!!$    else
!!$       write(*,*) "stop due to nv or vmax"
!!$       staryz_colnv(:) = 0.0_dp
!!$       !stop
!!$       !call MPI_Abort(MPI_COMM_WORLD, ierr)
!!$    endif

    
!!$    !
!!$    if (nx == nx_p .AND. ny == ny_p .AND. nz == nz_p .AND. &
!!$         plxyz_xmin == plxyz_xmin_p .AND. plxyz_xmax == plxyz_xmax_p .AND. &
!!$         plxyz_ymin == plxyz_ymin_p .AND. plxyz_ymax == plxyz_ymax_p .AND. &
!!$         plxyz_zmin == plxyz_zmin_p .AND. plxyz_zmax == plxyz_zmax_p) then
!!$    endif

  end subroutine read_results_txt


  
!!$ ****************************************************************************
!!$
!!$                                 utilities
!!$
!!$ ****************************************************************************

  
  !
  !>  \brief zeros the counting arrays
  !
  subroutine zero_sums()

    plrtp_sums_n(:,:,:) = 0
    plrtp_sums_v(:,:,:,:) = 0
    plrtp_sums_v2(:,:,:,:) = 0
!!$    plrtp_sums_vi(:,:,:,:,:) = 0
    plrtp_sums_vs(:,:,:,:) = 0
    
    plxyz_sums_colnxy(:,:) = 0
    plxyz_sums_colnyz(:,:) = 0
    plxyz_sums_colnxz(:,:) = 0
 
    staryz_sums_colnv(:) = 0

  end subroutine zero_sums


  !
  !>  \brief zeros the result arrays
  !
  subroutine zero_results()

    plrtp_n(:,:,:) = 0.0_dp
    plrtp_v(:,:,:,:) = 0.0_dp
    plrtp_v2(:,:,:,:) = 0.0_dp
    plrtp_t(:,:,:,:) = 0.0_dp
    plrtp_vs(:,:,:,:) = 0.0_dp
    !!$    plrtp_vi(:,:,:,:,:) = 0.0_dp

    plxyz_colnxy(:,:) = 0.0_dp
    plxyz_colnyz(:,:) = 0.0_dp
    plxyz_colnxz(:,:) = 0.0_dp
    
    staryz_colnv(:) = 0.0_dp

  end subroutine zero_results


  !
  !>  \brief returns cell indices for given x,r
  !
  subroutine locate_cell_index(x,r,indr,indt,indp)

    real(dp), intent(in) :: x(3)   !< position relative to planet
    real(dp), intent(in) :: r      !< distance from planet center
    integer, intent(out) :: indr   !< r index in array
    integer, intent(out) :: indt   !< theta index in array
    integer, intent(out) :: indp   !< phi index in array

    real(dp) :: theta, phi

    ! get cell index
    theta = acos(x(3)/r)
    phi = atan2(x(2),x(1))

    indr = ceiling((r-r0)/plrtp_delr)
    if (theta .eq. 0.0_dp) then
       indt = 1
    else
       indt = ceiling(theta/plrtp_deltheta)
    end if
    indp = ceiling((phi+pi)/plrtp_delphi)

  end subroutine locate_cell_index


end module regnum
