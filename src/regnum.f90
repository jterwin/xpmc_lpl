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
  integer, parameter :: plxyz_nx = 1000
  integer, parameter :: plxyz_ny = 400
  integer, parameter :: plxyz_nz = 400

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

  !integer :: staryz_sums_colnvx(staryz_ny, staryz_nz)
  !integer :: staryz_colnvx(staryz_ny, staryz_nz)
  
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
    use ExtFiles, only: Sol1Dstruct, ReadTommiSol
    use subs, only: interp

    real(dp) :: F, W
    real(dp) :: cell_rb(0:plrtp_nr), cell_volume(plrtp_nr,plrtp_ntheta,plrtp_nphi)
    integer :: ir, it, ip, ii, is

    type(Sol1Dstruct) :: tommisol
    integer, parameter :: N_tab = 100
    real(dp) :: r_tab(N_tab), coln_tab(N_tab)
    
    integer :: nstep
    real(dp) :: s, s_top, ds, rs, ns
    integer :: MMX1, MMX2, MMY1, MMY2, MMZ1, MMZ2
    real(dp) :: xmin, ymin, zmin, xc, yc, zc, r, coln, coln_sum
    integer :: mx, my, mz, ix, iy, iz, count
    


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


    !
    ! plxyz (add coln between R_planet and R0)
    !
    
    plxyz_colnxy(:,:) = plxyz_colnxy(:,:) * (W/plxyz_delx/plxyz_dely)
    plxyz_colnyz(:,:) = plxyz_colnyz(:,:) * (W/plxyz_dely/plxyz_delz)
    plxyz_colnxz(:,:) = plxyz_colnxz(:,:) * (W/plxyz_delx/plxyz_delz)

    
    ! create r_tab, coln_tab of ncol between R_planet and R0
    call ReadTommiSol(tommisol)
    tommisol%r(1) = 1.0_dp
    
    do ii = 1, N_tab
       r_tab(ii) = R_planet + (R0-R_planet)*real(ii-1,dp)/real(N_tab-1,dp)
       coln_tab(ii) = 0.0_dp
    end do
    
    do ii = 1, N_tab-1
       ! set up
       s_top = sqrt(R0**2 - r_tab(ii)**2)
       nstep = ceiling(s_top/1.0e6_dp)
       ds = s_top/real(nstep)

       ! trapezoidal
       call interp(tommisol%r, tommisol%n_H, r_tab(ii)/R_planet, ns)
       coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds
       do is = 1, nstep-1
          s = real(is,dp)*ds
          rs = sqrt(r_tab(ii)**2 + s**2)
          call interp(tommisol%r, tommisol%n_H, rs/R_planet, ns)
          coln_tab(ii) = coln_tab(ii) + ns*ds
       end do
       call interp(tommisol%r, tommisol%n_H, R0/R_planet, ns)
       coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds
       !write(*,'(I5,2ES12.4,I5, ES12.4)') ii, r_tab(ii)/R_planet, s_top/R_planet, nstep, coln_tab(ii)
    end do

    !ii = N_tab
    !write(*,'(I5,2ES12.4,I5, ES12.4)') ii, r_tab(ii)/r_planet, 0.0_dp/r_planet, 0, coln_tab(ii)
    
    coln_tab = coln_tab*2.0_dp

    
    MMX1 = floor(-(r0+plxyz_xmin)/plxyz_delx)
    MMX2 = floor((r0-plxyz_xmin)/plxyz_delx)
    MMY1 = floor(-(r0+plxyz_ymin)/plxyz_dely)
    MMY2 = floor((r0-plxyz_ymin)/plxyz_dely)
    MMZ1 = floor(-(r0+plxyz_zmin)/plxyz_delz)
    MMZ2 = floor((r0-plxyz_zmin)/plxyz_delz)

!!$    write(*,'(A,2I5)') 'MMX', MMX1, MMX2
!!$    write(*,'(A,2I5)') 'MMY', MMY1, MMY2
!!$    write(*,'(A,2I5)') 'MMZ', MMZ1, MMZ2
!!$    
!!$    write(*,'(3F10.3)') (plxyz_xmin + MMX1*plxyz_delx)/R_planet, -r0/R_planet, (plxyz_xmin + (MMX1+1)*plxyz_delx)/R_planet
!!$    write(*,'(3F10.3)') (plxyz_xmin + MMX2*plxyz_delx)/R_planet,  r0/R_planet, (plxyz_xmin + (MMX2+1)*plxyz_delx)/R_planet
!!$    write(*,'(3F10.3)') (plxyz_ymin + MMY1*plxyz_dely)/R_planet, -r0/R_planet, (plxyz_ymin + (MMY1+1)*plxyz_dely)/R_planet
!!$    write(*,'(3F10.3)') (plxyz_ymin + MMY2*plxyz_dely)/R_planet,  r0/R_planet, (plxyz_ymin + (MMY2+1)*plxyz_dely)/R_planet
!!$    write(*,'(3F10.3)') (plxyz_zmin + MMZ1*plxyz_delz)/R_planet, -r0/R_planet, (plxyz_zmin + (MMZ1+1)*plxyz_delz)/R_planet
!!$    write(*,'(3F10.3)') (plxyz_zmin + MMZ2*plxyz_delz)/R_planet,  r0/R_planet, (plxyz_zmin + (MMZ2+1)*plxyz_delz)/R_planet


    ! fix plxyz_colnxy
    do mx = MMX1, MMX2
       do my = MMY1, MMY2
          xmin = plxyz_xmin + mx*plxyz_delx
          ymin = plxyz_ymin + my*plxyz_dely
          count = 0
          coln_sum = 0.0_dp
          do ix = 1,20
             do iy = 1,20
                xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/20.0_dp
                yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/20.0_dp
                r = sqrt(xc**2+yc**2)
                if ( (r > r_planet) .and. (r < r0) ) then
                   call interp(r_tab, coln_tab, r, coln)
                   coln_sum = coln_sum + coln
                   count = count + 1
                end if
             end do
          end do
          if (count == 0) then
             coln = 0.0_dp
          else
             coln = coln_sum/count
          end if
          !write(*,'(I5,I5,ES12.4)') mx, my, coln
          plxyz_colnxy(mx+1,my+1) = plxyz_colnxy(mx+1,my+1) + coln
       end do
    end do

    ! fix plxyz_colnyz
    do my = MMY1, MMY2
       do mz = MMZ1, MMZ2
          ymin = plxyz_ymin + my*plxyz_dely
          zmin = plxyz_zmin + mz*plxyz_delz
          count = 0
          coln_sum = 0.0_dp
          do iy = 1,20
             do iz = 1,20
                yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/20.0_dp
                zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/20.0_dp
                r = sqrt(yc**2+zc**2)
                if ( (r > r_planet) .and. (r < r0) ) then
                   call interp(r_tab, coln_tab, r, coln)
                   coln_sum = coln_sum + coln
                   count = count+1
                end if
             end do
          end do
          if (count == 0) then
             coln = 0.0_dp
          else
             coln = coln_sum/count
          end if
          !write(*,'(I5,I5,3ES12.4)') my, mz, ymin/R_planet, zmin/R_planet, coln
          plxyz_colnyz(my+1,mz+1) = plxyz_colnyz(my+1,mz+1) + coln
       end do
    end do

    ! fix plxyz_colnxz
    do mx = MMX1, MMX2
       do mz = MMZ1, MMZ2
          xmin = plxyz_xmin + mx*plxyz_delx
          zmin = plxyz_zmin + mz*plxyz_delz
          count = 0
          coln_sum = 0.0_dp
          do ix = 1,20
             do iz = 1,20
                xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/20.0_dp
                zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/20.0_dp
                r = sqrt(xc**2+zc**2)
                if ( (r > r_planet) .and. (r < r0) ) then
                   call interp(r_tab, coln_tab, r, coln)
                   coln_sum = coln_sum + coln
                   count = count+1
                end if
             end do
          end do
          if (count == 0) then
             coln = 0.0_dp
          else
             coln = coln_sum/count
          end if
          !write(*,'(I5,I5,ES12.4)') my, mz, coln
          plxyz_colnxz(mx+1,mz+1) = plxyz_colnxz(mx+1,mz+1) + coln
       end do
    end do


    !
    ! staryz 
    !

    ! todo, remove normalization->scale by W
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

    use hdf5_utils
    
    character(len=*), intent(in) :: filename              !< the filename
    character(len=*), intent(in), optional :: groupname   !< the subgroup name

    integer(HID_T) :: file_id, group_id, loc_id
    logical :: link_exists

    ! bin edges
    real(dp), allocatable :: r(:), theta(:), phi(:), x(:), y(:), z(:), v(:)
    integer :: ii


    ! 
    write(*,*) "writing to hdf file " // filename
    
    ! open file
    call hdf_open_file(file_id,  filename, STATUS='NEW')

    ! open group
    if (present(groupname)) then
       call hdf_exists(file_id, groupname, link_exists)
       if (link_exists) then
          call hdf_open_group(file_id, groupname, group_id)
       else
          call hdf_create_group(file_id, groupname)
          call hdf_open_group(file_id, groupname, group_id)
       endif
       loc_id = group_id   ! will write to the group
    else
       loc_id = file_id   ! otherwise write to file root
    end if


    ! write parameters
    call hdf_write_attribute(loc_id, "", "R_planet", R_planet)
    call hdf_write_attribute(loc_id, "", "R_star", R_star)
    call hdf_write_attribute(loc_id, "", "R_orbit", R_orbit)


    !
    ! write out plrtp group
    !

    ! create group
    call hdf_create_group(loc_id, "plrtp")
    
    ! write r, theta, phi
    allocate( r(0:plrtp_nr), theta(0:plrtp_ntheta), phi(0:plrtp_nphi) )
    forall (ii = 0:plrtp_nr)         r(ii) = r0 + real(ii,dp)*plrtp_delr
    forall (ii = 0:plrtp_ntheta) theta(ii) = real(ii,dp)*plrtp_deltheta
    forall (ii = 0:plrtp_nphi)     phi(ii) = real(ii,dp)*plrtp_delphi
    call hdf_write_dataset(loc_id, "plrtp/r", r)
    call hdf_write_dataset(loc_id, "plrtp/theta", theta)
    call hdf_write_dataset(loc_id, "plrtp/phi", phi)
    deallocate( r, theta, phi )
    
    ! write datasets: plrtp_n, plrtp_v, plrtp_t
    call hdf_write_dataset(loc_id, "plrtp/n", plrtp_n)
    call hdf_write_dataset(loc_id, "plrtp/v", plrtp_v)
    call hdf_write_dataset(loc_id, "plrtp/T", plrtp_t)

    ! write vs, plrtp_vs 
    allocate( v(0:plrtp_nvs) )
    forall (ii = 0:plrtp_nvs) v(ii) = plrtp_vsmin + real(ii,dp)*plrtp_delvs
    call hdf_write_dataset(loc_id, "plrtp/vs_grid", v)
    deallocate( v )
    call hdf_write_dataset(loc_id, "plrtp/vs", plrtp_vs)
    
    !
    ! write out plxyz group
    !

    ! create group
    call hdf_create_group(loc_id, "plxyz")

    ! write x, y, z
    allocate( x(0:plxyz_nx), y(0:plxyz_ny), z(0:plxyz_nz) )
    forall (ii = 0:plxyz_nx) x(ii) = plxyz_xmin + real(ii,dp)*plxyz_delx
    forall (ii = 0:plxyz_ny) y(ii) = plxyz_ymin + real(ii,dp)*plxyz_dely
    forall (ii = 0:plxyz_nz) z(ii) = plxyz_zmin + real(ii,dp)*plxyz_delz
    call hdf_write_dataset(loc_id, "plxyz/x", x)
    call hdf_write_dataset(loc_id, "plxyz/y", y)
    call hdf_write_dataset(loc_id, "plxyz/z", z)
    deallocate( x, y, z )

    ! write datasets: plxyz_colnxy, plxyz_colnyz, plxyz_colnxz
    call hdf_write_dataset(loc_id, "plxyz/colnxy", plxyz_colnxy)
    call hdf_write_dataset(loc_id, "plxyz/colnyz", plxyz_colnyz)
    call hdf_write_dataset(loc_id, "plxyz/colnxz", plxyz_colnxz)

    
    !
    ! write out staryz group
    !




    ! close file
!!$    call hdf_exists(file_id, "plxyz/", link_exists)
!!$    call hdf_exists(file_id, "plxyz/colnxy", link_exists)
!!$    call hdf_exists(file_id, "group1/subgroup2/somedata", link_exists)
    call hdf_close_file(file_id)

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
