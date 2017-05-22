
!>  \brief routines to histograms and tabulation
!>
!>  \todo
!>   - adapt staryz_colnv(nv) to staryz_colnvx(ny,nz,nv)
!>     - adapt staryz_colnv with position along sun to create multiple views (possibly in a structure)
!>   - use preprocessor directives to control grid refinements (test, production)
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
  !integer, parameter :: nr = 200, ntheta = 73, nphi = 144

  real(dp), parameter :: plrtp_delr = (rt-r0)/plrtp_nr
  real(dp), parameter :: plrtp_deltheta = pi/plrtp_ntheta
  real(dp), parameter :: plrtp_delphi = 2.0_dp*pi/plrtp_nphi

  ! averages
  integer  :: plrtp_sums_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)      
  real(dp) :: plrtp_sums_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)    
  real(dp) :: plrtp_sums_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)   

  real(dp) :: plrtp_n(plrtp_nr,plrtp_ntheta,plrtp_nphi)      !< MC result for density
  real(dp) :: plrtp_v(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)    !< MC result for velocity
  real(dp) :: plrtp_v2(plrtp_nr,plrtp_ntheta,plrtp_nphi,3)   !< MC result for v^2
  real(dp) :: plrtp_t(plrtp_nr,plrtp_ntheta,plrtp_nphi,4)    !< MC result for temperature

  !>  \}

  
  !>  \defgroup stsec Conical cross section from star in r, theta, phi
  !>  \{
  ! 20 / 0.2654, 25 / 0.3275, 30 / 0.3872
  integer, parameter :: stsec_nr = 120
  integer, parameter :: stsec_ntheta = 80
  integer, parameter :: stsec_nphi = 80

  real(dp), parameter :: stsec_rmin = R_orbit - 20.0_dp*R_planet
  real(dp), parameter :: stsec_rmax = R_orbit + 40.0_dp*R_planet
  real(dp), parameter :: stsec_thetamin = pi/2.0_dp - 0.2654_dp
  real(dp), parameter :: stsec_thetamax = pi/2.0_dp + 0.2654_dp
  real(dp), parameter :: stsec_phimin = -0.2654_dp
  real(dp), parameter :: stsec_phimax = 0.2654_dp

  real(dp), parameter :: stsec_delr = (stsec_rmax-stsec_rmin)/stsec_nr
  real(dp), parameter :: stsec_deltheta = (stsec_thetamax-stsec_thetamin)/stsec_ntheta
  real(dp), parameter :: stsec_delphi = (stsec_phimax-stsec_phimin)/stsec_nphi

  integer  :: stsec_sums_n(stsec_nr, stsec_ntheta, stsec_nphi)
  real(dp) :: stsec_n(stsec_nr, stsec_ntheta, stsec_nphi)

  
!!$  integer, parameter  :: stsec_nv   = 61
!!$  real(dp), parameter :: stsec_delv = 12330.3387_dp/2.0_dp    ! 0.05 Angstrom / 2
!!$  real(dp), parameter :: stsec_vmax = 30.5_dp*stsec_delv
!!$  real(dp), parameter :: stsec_vmin = -30.5_dp*stsec_delv
!!$
!!$  integer, parameter  :: stsec_nv   = 31
!!$  real(dp), parameter :: stsec_delv = 12330.3387_dp    ! 0.05 Angstrom
!!$  real(dp), parameter :: stsec_vmax = 15.5_dp*stsec_delv
!!$  real(dp), parameter :: stsec_vmin = -15.5_dp*stsec_delv

  integer, parameter  :: stsec_nv   = 41
  real(dp), parameter :: stsec_vmax = 200.0e3_dp
  real(dp), parameter :: stsec_vmin = -200.0e3_dp
  real(dp), parameter :: stsec_delv = (stsec_vmax-stsec_vmin)/stsec_nv
  
  integer  :: stsec_sums_nvx(stsec_nv, stsec_nr, stsec_nphi, stsec_nphi)
  real(dp) :: stsec_nvx(stsec_nv, stsec_nr, stsec_nphi, stsec_nphi)

  !> \}

  
  !>  \defgroup plxyz Planet views in xyz coordinates
  !>  \{
  ! column grid properties
  integer, parameter :: plxyz_nx = 600
  integer, parameter :: plxyz_ny = 600
  integer, parameter :: plxyz_nz = 400

  real(dp), parameter :: plxyz_xmin = -2.5_dp*R_orbit
  real(dp), parameter :: plxyz_xmax = 0.5_dp*R_orbit
  real(dp), parameter :: plxyz_ymin = -1.5_dp*R_orbit
  real(dp), parameter :: plxyz_ymax = 1.5_dp*R_orbit
  real(dp), parameter :: plxyz_zmin = -R_orbit
  real(dp), parameter :: plxyz_zmax = R_orbit

  real(dp), parameter :: plxyz_delx = (plxyz_xmax-plxyz_xmin)/plxyz_nx
  real(dp), parameter :: plxyz_dely = (plxyz_ymax-plxyz_ymin)/plxyz_ny
  real(dp), parameter :: plxyz_delz = (plxyz_zmax-plxyz_zmin)/plxyz_nz

  integer :: plxyz_sums_colnxy(plxyz_nx,plxyz_ny)
  integer :: plxyz_sums_colnyz(plxyz_ny,plxyz_nz)
  integer :: plxyz_sums_colnxz(plxyz_nx,plxyz_nz)

  real(dp) :: plxyz_colnxy(plxyz_nx,plxyz_ny)       !< MC result for column density in xy
  real(dp) :: plxyz_colnyz(plxyz_ny,plxyz_nz)       !< MC result for column density in xz
  real(dp) :: plxyz_colnxz(plxyz_nx,plxyz_nz)       !< MC result for column density in xz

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
!!$  integer, parameter  :: staryz_nv   = 60
!!$  real(dp), parameter :: staryz_delv = 12330.3387_dp/2.0_dp    ! 0.05 Angstrom / 2
!!$  real(dp), parameter :: staryz_vmax = 30.0_dp*staryz_delv
!!$  real(dp), parameter :: staryz_vmin = -30.0_dp*staryz_delv

  integer  :: staryz_sums_coln(staryz_ny, staryz_nz)
  real(dp) :: staryz_coln(staryz_ny, staryz_nz)   !< MC result for coln over stellar disc

  integer  :: staryz_sums_colnv(staryz_nv, staryz_ny, staryz_nz)
  real(dp) :: staryz_colnv(staryz_nv, staryz_ny, staryz_nz)
  real(dp) :: staryz_colnvb(staryz_nv, staryz_ny, staryz_nz)

  real(dp) :: staryz_dA(staryz_ny,staryz_nz)
  real(dp) :: staryz_trans_v(staryz_nv)
  real(dp) :: staryz_trans_vb(staryz_nv)

  real(dp) :: staryz_tau_v(staryz_ny, staryz_nz)
  real(dp) :: staryz_tau_vb(staryz_ny, staryz_nz)

  !> \}


  !>  \defgroup startran Star views in yz coordinates (ie stellar transit)
  !>  \{
  integer, parameter :: startran_ny = staryz_ny
  integer, parameter :: startran_nz = staryz_nz

  real(dp), parameter :: startran_ymin = staryz_ymin
  real(dp), parameter :: startran_ymax = staryz_ymax
  real(dp), parameter :: startran_zmin = staryz_zmin
  real(dp), parameter :: startran_zmax = staryz_ymax

  real(dp), parameter :: startran_dely = staryz_dely
  real(dp), parameter :: startran_delz = staryz_delz

  integer, parameter  :: startran_nv   = staryz_nv
  real(dp), parameter :: startran_vmax = staryz_vmax
  real(dp), parameter :: startran_vmin = staryz_vmin
  real(dp), parameter :: startran_delv = staryz_delv

  integer, parameter  :: startran_ntrans = 5
  real(dp), parameter :: startran_thetamin = -0.15_dp
  real(dp), parameter :: startran_thetamax = 0.15_dp

  real(dp) :: startran_theta(startran_ntrans)
  real(dp) :: startran_xpos(startran_ntrans), startran_ypos(startran_ntrans), startran_zpos(startran_ntrans)
  real(dp) :: startran_rmatrix(3, 3, startran_ntrans)

  integer  :: startran_sums_coln(startran_ny, startran_nz, startran_ntrans)
  real(dp) :: startran_coln(startran_ny, startran_nz, startran_ntrans)       !< MC result for coln over stellar disc

  integer  :: startran_sums_colnv(staryz_nv, staryz_ny, staryz_nz, startran_ntrans)
  real(dp) :: startran_colnv(staryz_nv, staryz_ny, staryz_nz, startran_ntrans)

  real(dp) :: startran_dA(staryz_ny,staryz_nz, startran_ntrans)
  real(dp) :: startran_trans_v(staryz_nv, startran_ntrans)
  real(dp) :: startran_trans_vb(staryz_nv, startran_ntrans)

  real(dp) :: startran_tau_v(staryz_ny, staryz_nz, startran_ntrans)
  real(dp) :: startran_tau_vb(staryz_ny, staryz_nz, startran_ntrans)

  !> \}

  
contains


  !>  \brief just prints out some values
  subroutine init_regnum()

    use params, only: theta_inc

    integer :: nt

    call zero_sums()
    call zero_results()

    ! initialize some arrars for startran
    do nt = 1, startran_ntrans
       startran_theta(nt) = startran_thetamin + (startran_thetamax-startran_thetamin)*real(nt-1,dp)/real(startran_ntrans-1,dp)

       startran_xpos(nt) =  R_orbit*cos(startran_theta(nt))*cos(theta_inc)
       startran_ypos(nt) =  R_orbit*sin(startran_theta(nt))
       startran_zpos(nt) = -R_orbit*cos(startran_theta(nt))*sin(theta_inc)

       startran_rmatrix(1, 1, nt) = cos(startran_theta(nt))*cos(theta_inc)
       startran_rmatrix(1, 2, nt) = -sin(startran_theta(nt))*cos(theta_inc)
       startran_rmatrix(1, 3, nt) = sin(theta_inc)
       startran_rmatrix(2, 1, nt) = sin(startran_theta(nt))
       startran_rmatrix(2, 2, nt) = cos(startran_theta(nt))
       startran_rmatrix(2, 3, nt) = 0.0_dp
       startran_rmatrix(3, 1, nt) = -cos(startran_theta(nt))*sin(theta_inc)
       startran_rmatrix(3, 2, nt) = sin(startran_theta(nt))*sin(theta_inc)
       startran_rmatrix(3, 3, nt) = cos(theta_inc)

!!$       write(*,'(I5,4F10.3)') nt, startran_theta(nt), (startran_xpos(nt)-R_orbit)/R_planet, &
!!$            startran_ypos(nt)/R_planet, startran_zpos(nt)/R_planet
    end do

  end subroutine init_regnum


!!$ ****************************************************************************
!!$
!!$                                sums/results
!!$
!!$ ****************************************************************************


  !>  \brief updates sum arrays, done every step
  subroutine increment_sums(x, v, r, xs, rs, all_views)

    !use params, ONLY: r0, rt, r_planet, r_star
    use subs, only: Vxyz_to_Vrtp

    real(dp), intent(inout) :: x(3)    !< position relative to the planet
    real(dp), intent(inout) :: v(3)    !< velocity
    real(dp), intent(inout) :: r       !< radius
    real(dp), intent(inout) :: xs(3)   !< position relative to sun
    real(dp), intent(inout) :: rs      !< radius from the sun
    logical, intent(in) :: all_views   !< if .false., only do plrtp

    integer :: indr, indt, indp
    integer :: indx, indy, indz
    integer :: indv

    real(dp) :: xtemp(3), vtemp(3), vxtemp, rtemp
    integer :: it

    ! plrtp view
    if (r > r0 .and. r < rt) then
       
       call locate_plrtp_index(x, r, indr, indt, indp)
       plrtp_sums_n(indr,indt,indp)    = plrtp_sums_n(indr,indt,indp) + 1
       
       vtemp = Vxyz_to_Vrtp(v,x)
       plrtp_sums_v(indr,indt,indp,:)  = plrtp_sums_v(indr,indt,indp,:) + vtemp
       plrtp_sums_v2(indr,indt,indp,:) = plrtp_sums_v2(indr,indt,indp,:) + vtemp**2

    endif
    
    ! stsec view
    call locate_stsec_index(xs, rs, indr, indt, indp)
    if ( (indr > 0) .and. (indt > 0) .and. (indp > 0) ) then
       
       stsec_sums_n(indr,indt,indp) = stsec_sums_n(indr,indt,indp) + 1

       if ( (v(1) > stsec_vmin) .and. (v(1) < stsec_vmax) ) then
          indv = floor( (v(1)-stsec_vmin)/stsec_delv )
          stsec_sums_nvx(indv,indr,indt,indp) = stsec_sums_nvx(indv,indr,indt,indp) + 1
       end if
       
    end if

    ! stop here for quick sims
    if (all_views .eqv. .true.) then

       ! column sums for plxyz
       indx = ceiling((x(1)-plxyz_xmin)/plxyz_delx)
       indy = ceiling((x(2)-plxyz_ymin)/plxyz_dely)
       indz = ceiling((x(3)-plxyz_zmin)/plxyz_delz)
       if ( (x(1) > plxyz_xmin) .and. (x(1) < plxyz_xmax) .and. &
            (x(2) > plxyz_ymin) .and. (x(2) < plxyz_ymax) ) then
          plxyz_sums_colnxy(indx,indy) = plxyz_sums_colnxy(indx,indy) + 1
       endif
       if ( (x(2) > plxyz_ymin) .and. (x(2) < plxyz_ymax) .and. &
            (x(3) > plxyz_zmin) .and. (x(3) < plxyz_zmax) ) then
          plxyz_sums_colnyz(indy,indz) = plxyz_sums_colnyz(indy,indz) + 1
       endif
       if ( (xs(1) > 0.0_dp) .and. &
            (x(1) > plxyz_xmin) .and. (x(1) < plxyz_xmax) .and. &
            (x(3) > plxyz_zmin) .and. (x(3) < plxyz_zmax) ) then
          plxyz_sums_colnxz(indx,indz) = plxyz_sums_colnxz(indx,indz) + 1
       endif


       ! column sums for staryz
       indy = ceiling((x(2)-staryz_ymin)/staryz_dely)
       indz = ceiling((x(3)-staryz_zmin)/staryz_delz)
       if ( (xs(1) > 0.0_dp) .and. &
            (x(2) > staryz_ymin) .and. (x(2) < staryz_ymax) .and. &
            (x(3) > staryz_zmin) .and. (x(3) < staryz_zmax) ) then

          staryz_sums_coln(indy,indz) = staryz_sums_coln(indy,indz) + 1

          if ( (v(1) > staryz_vmin) .and. (v(1) < staryz_vmax) ) then
             indv = ceiling((v(1) - staryz_vmin)/staryz_delv)
             staryz_sums_colnv(indv,indy,indz) = staryz_sums_colnv(indv,indy,indz) + 1
          end if
       endif


       ! column sums for startran
       do it = 1, startran_ntrans

          xtemp(:) = (x(1)+R_orbit)*startran_rmatrix(:,1,it) + &
               x(2)*startran_rmatrix(:,2,it) + x(3)*startran_rmatrix(:,3,it)

          if ( (xtemp(1) > 0.0_dp) .and. &
               (xtemp(2) > startran_ymin) .and. (xtemp(2) < startran_ymax) .and. &
               (xtemp(3) > startran_zmin) .and. (xtemp(3) < startran_zmax) ) then
             indy = ceiling((xtemp(2)-startran_ymin)/startran_dely)
             indz = ceiling((xtemp(3)-startran_zmin)/startran_delz)
             startran_sums_coln(indy,indz,it) = startran_sums_coln(indy,indz,it) + 1

             rtemp = sqrt(xtemp(1)**2+xtemp(2)**2+xtemp(3)**2)
             !vxtemp = (xtemp(1)*(sqrt(rtemp**2-xtemp(3)**2)*v(1)-xtemp(3)*v(3))/rtemp-xtemp(2)*v(2))/rtemp
             !vxtemp = (xtemp(1)*v(1)-xtemp(2)*v(2)-xtemp(3)*v(3))/rtemp
             vxtemp = (v(1)*startran_xpos(it)-v(2)*startran_ypos(it)-v(3)*startran_zpos(it))/R_orbit
             if ( (vxtemp > startran_vmin) .and. (vxtemp < startran_vmax) ) then
                indv = ceiling((vxtemp - startran_vmin)/startran_delv)
                startran_sums_colnv(indv,indy,indz,it) = startran_sums_colnv(indv,indy,indz,it) + 1
             end if

             
          endif
       end do

    end if


!!$    ! line of sight veloxity histogram
!!$    rho = sqrt(x(2)**2+x(3)**2)
!!$    if (rho .gt. r_planet .and. rho .lt. r_star) then
!!$       indv = ceiling((v(1)-staryz_vmin)/staryz_delv)
!!$       ! change if to ( staryz_nv < v(1) < staryz_nv )
!!$       if (indv .ge. 1 .and. indv .le. staryz_nv) then
!!$          staryz_sums_colnv(indv) = staryz_sums_colnv(indv) + 1
!!$       endif
!!$    endif


  end subroutine increment_sums


  !>  \brief adds the sums to results (for weight vdf)
  subroutine add_sums_to_results(weight, all_views)

    real(dp), intent(in) :: weight
    logical, intent(in) :: all_views   !< if .false., only do plrtp

    plrtp_n(:,:,:)    = plrtp_n(:,:,:)    + real(plrtp_sums_n(:,:,:),dp)*weight
    plrtp_v(:,:,:,:)  = plrtp_v(:,:,:,:)  + plrtp_sums_v(:,:,:,:)*weight
    plrtp_v2(:,:,:,:) = plrtp_v2(:,:,:,:) + plrtp_sums_v2(:,:,:,:)*weight
!!$    plrtp_vs(:,:,:,:) = plrtp_vs(:,:,:,:) + real(plrtp_sums_vs(:,:,:,:), dp)*weight

    stsec_n(:,:,:)     = stsec_n(:,:,:)     + real(stsec_sums_n(:,:,:),dp)*weight
    stsec_nvx(:,:,:,:) = stsec_nvx(:,:,:,:) + real(stsec_sums_nvx(:,:,:,:),dp)*weight

    
    ! stop here for quick sims
    if (all_views .eqv. .true.) then
       plxyz_colnxy(:,:) = plxyz_colnxy(:,:) + plxyz_sums_colnxy(:,:)*weight
       plxyz_colnyz(:,:) = plxyz_colnyz(:,:) + plxyz_sums_colnyz(:,:)*weight
       plxyz_colnxz(:,:) = plxyz_colnxz(:,:) + plxyz_sums_colnxz(:,:)*weight

       staryz_coln(:,:)    = staryz_coln(:,:)    + real(staryz_sums_coln(:,:),dp)*weight
       staryz_colnv(:,:,:) = staryz_colnv(:,:,:) + real(staryz_sums_colnv(:,:,:),dp)*weight

       startran_coln(:,:,:)    = startran_coln(:,:,:)    + real(startran_sums_coln(:,:,:),dp)*weight
       startran_colnv(:,:,:,:) = startran_colnv(:,:,:,:) + real(startran_sums_colnv(:,:,:,:),dp)*weight
    end if

  end subroutine add_sums_to_results


  !>  \brief scales the sums to MC results based on number of particle and time steps
  !>
  !>  \f[ F = \frac{1}{\sqrt{2\pi}} n_0 v_{t0} \f]
  !>  \f[ W = \left( 4 \pi r_0^2 F dt \right)/N_{particles} \f]
  subroutine scale_results(all_views)

    use constants, only: pi, m_H, rkb
    use params, only: n0, dt, n_particles, gamma_v, sigma_v0
    use ExtFiles, only: Sol1Dstruct, ReadTommiSol
    use subs, only: interp

    logical, intent(in) :: all_views   !< if .false., only do plrtp

    real(dp) :: F, W
    real(dp) :: plrtp_rb(0:plrtp_nr), plrtp_volume(plrtp_nr,plrtp_ntheta,plrtp_nphi)
    real(dp) :: stsec_rb(0:stsec_nr), stsec_volume(stsec_nr,stsec_ntheta,stsec_nphi)
    integer :: ir, it, ip, ii

    real(dp), allocatable :: v(:), vc(:), ltcdf(:), flux_vc(:)
    !real(dp) :: v(0:staryz_nv), vc(staryz_nv), ltcdf(staryz_nv), flux_vc(staryz_nv)
    
    type(Sol1Dstruct) :: tommisol
    integer, parameter :: N_tab = 100
    real(dp) :: r_tab(N_tab), coln_tab(N_tab), colnv_tab(staryz_nv,N_tab)

    integer :: is, nstep
    real(dp) :: s, s_top, ds, rs, ns, ts, vts

    integer, parameter :: nbref =10
    integer :: MMR1, MMR2, MMT1, MMT2, MMP1, MMP2
    integer :: mr, mt, mp
    real(dp) :: rmin, tmin, pmin, rsc, thetac, phic, dVol, ntemp, ttemp, vt
    
    integer :: MMX1, MMX2, MMY1, MMY2, MMZ1, MMZ2
    integer :: mx, my, mz, ix, iy, iz, iv, count
    real(dp) :: xmin, ymin, zmin, xc, yc, zc, r, rc
    real(dp) :: coln, coln_sum, colnv(staryz_nv), colnv_sum(staryz_nv)

    real(dp) :: temp_colnvb(startran_nv, startran_ny, startran_nz)
    

    
    call ReadTommiSol(tommisol)
    tommisol%r(1) = 1.0_dp
    
    !
    !
    !
    write(*,'(5x,A)',advance='no') "scaling results: "
    F = n0*vt0/sqrt(2.0_dp*pi)
    W = F*4*pi*r0**2*dt/N_particles
    !write(*,*) F,W


    !
    !
    !
    write(*,'(A)',advance='no') "plrtp"
    
    do ir = 0, plrtp_nr
       plrtp_rb(ir) = r0 + real(ir,dp)*plrtp_delr
    enddo
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
             plrtp_volume(ir,it,ip) = (plrtp_rb(ir)**3-plrtp_rb(ir-1)**3)*&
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
          plrtp_t(:,:,:,ii)  = (plrtp_v2(:,:,:,ii) - plrtp_v(:,:,:,ii)**2)*m_H/rkb
       elsewhere
          plrtp_v(:,:,:,ii) = 0.0_dp
          plrtp_v2(:,:,:,ii) = 0.0_dp
          plrtp_t(:,:,:,ii) = 0.0_dp
       endwhere
    enddo
    plrtp_t(:,:,:,4) = sum(plrtp_t(:,:,:,1:3),dim=4)/3.0_dp
    plrtp_n(:,:,:) = plrtp_n(:,:,:) / plrtp_volume(:,:,:) * W

    
    !
    ! stsec 
    !
    write(*,'(A)',advance='no') ", stsec"
    do ir = 0, stsec_nr
       stsec_rb(ir) = stsec_rmin + real(ir,dp)*stsec_delr
    enddo
    do ir = 1, stsec_nr
       do it = 1, stsec_ntheta
          do ip = 1, stsec_nphi
             stsec_volume(ir,it,ip) = (stsec_rb(ir)**3-stsec_rb(ir-1)**3) * &
                  (cos(stsec_thetamin+real(it-1,dp)*stsec_deltheta)-cos(stsec_thetamin+real(it,dp)*stsec_deltheta)) * &
                  stsec_delphi/3.0_dp
          enddo
       enddo
    enddo
    
    allocate( v(0:stsec_nv), vc(stsec_nv) )
    v(0) = stsec_vmin
    do iv = 1, stsec_nv
       v(iv) = stsec_vmin + real(iv,dp)*stsec_delv
       vc(iv) = stsec_vmin + (real(iv)-0.5_dp)*stsec_delv
    end do
    
    stsec_n(:,:,:) = stsec_n(:,:,:) * W
    stsec_nvx(:,:,:,:) = stsec_nvx(:,:,:,:) * W / stsec_delv
!!$    do iv = 1, stsec_nv
!!$       stsec_nvx(iv,:,:,:) = stsec_nvx(iv,:,:,:) / stsec_volume
!!$    end do
    
    MMR1 = floor((R_orbit-R0-stsec_rmin)/stsec_delr)
    MMR2 = floor((R_orbit+R0-stsec_rmin)/stsec_delr)
    MMT1 = floor((pi/2.0_dp-R0/R_orbit-stsec_thetamin)/stsec_deltheta)
    MMT2 = floor((pi/2.0_dp+R0/R_orbit-stsec_thetamin)/stsec_deltheta)
    MMP1 = floor((-R0/R_orbit-stsec_phimin)/stsec_delphi)
    MMP2 = floor(( R0/R_orbit-stsec_phimin)/stsec_delphi)

!!$    write(*,*) MMR1, MMR2
!!$    write(*,*) MMT1, MMT2
!!$    write(*,*) MMP1, MMP2
    
    do mr = MMR1, MMR2
       do mt = MMT1, MMT2
          do mp = MMP1, MMP2
             rmin = stsec_rmin     + real(mr,dp)*stsec_delr
             tmin = stsec_thetamin + real(mt,dp)*stsec_deltheta
             pmin = stsec_phimin   + real(mp,dp)*stsec_delphi
             dVol = stsec_volume(mr,mt,mp)/real(nbref**3,dp)
             !write(*,*) mr, mt, mp, stsec_volume(mr,mt,mp), dVol
             do ir = 1, nbref
                do it = 1, nbref
                   do ip = 1, nbref
                      
                      rsc    = rmin + (real(ir,dp)-0.5)*stsec_delr/real(nbref,dp)
                      thetac = tmin + (real(it,dp)-0.5)*stsec_deltheta/real(nbref,dp)
                      phic   = pmin + (real(ip,dp)-0.5)*stsec_delphi/real(nbref,dp)
                      xc = rsc*sin(thetac)*cos(phic) - R_orbit
                      yc = rsc*sin(thetac)*sin(phic)
                      zc = rsc*cos(thetac)
                      rc = sqrt(xc*xc + yc*yc + zc*zc)

                      if (rc < R_planet) then
                         stsec_volume(mr+1,mt+1,mp+1) = stsec_volume(mr+1,mt+1,mp+1) - dVol
                      elseif (rc < R0 ) then
                         call interp(tommisol%r, tommisol%n_H, rc/R_planet, ntemp)
                         stsec_n(mr+1,mt+1,mp+1) = stsec_n(mr+1,mt+1,mp+1) + ntemp*dVol

                         call interp(tommisol%r, tommisol%n_H, rc/R_planet, ttemp)
                         vt = sqrt(rkb*ttemp/m_H)
                         !stsec_nvx(:,mr+1,mt+1,mp+1) = ntemp*(1.0_dp/vt/sqrt(2.0_dp*pi))*exp(-0.5_dp*(vc/vt)**2)*dVol
                      end if

                   end do
                end do
             end do
             !write(*,*) stsec_volume(mr,mt,mp)
          enddo
       enddo
    enddo

    dVol = stsec_volume(1,1,1)/(nbref**3)
    !write(*,*) dVol

    
    where (stsec_volume > dVol) 
       stsec_n = stsec_n / stsec_volume
    elsewhere
       stsec_n = 1.0e50_dp
    end where

    do iv = 1, stsec_nv
       where (stsec_volume > dVol) 
          stsec_nvx(iv,:,:,:) = stsec_nvx(iv,:,:,:) / stsec_volume
       elsewhere
          stsec_nvx(iv,:,:,:) = 1.0e50_dp
       end where
    end do

    deallocate( v, vc )
    
    !
    ! stop here for quick sims
    !
    if (all_views .eqv. .true.) then

       
       allocate( v(0:staryz_nv), vc(staryz_nv), ltcdf(staryz_nv), flux_vc(staryz_nv) )
    
       forall(iv = 0:staryz_nv) v(iv) = staryz_vmin + real(iv,dp)*staryz_delv
       forall(iv = 1:staryz_nv) vc(iv) = staryz_vmin + (real(iv,dp)-0.5_dp)*staryz_delv
       flux_vc(:) = 1.0_dp  !< \todo

       
       !
       ! create r_tab, coln_tab of ncol between R_planet and R0
       !
       do ii = 1, N_tab
          r_tab(ii) = R_planet + (R0-R_planet)*real(ii-1,dp)/real(N_tab-1,dp)
          coln_tab(ii) = 0.0_dp
          colnv_tab(:,ii) = 0.0_dp
       end do
       
       do ii = 1, N_tab-1
          ! set up
          s_top = sqrt(R0**2 - r_tab(ii)**2)
          nstep = ceiling(s_top/1.0e6_dp)
          ds = s_top/real(nstep)

          ! trapezoidal
          call interp(tommisol%r, tommisol%n_H, r_tab(ii)/R_planet, ns)
          coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds

          call interp(tommisol%r, tommisol%T, r_tab(ii)/R_planet, ts)
          vts = sqrt(rkb*Ts/m_H)
          colnv_tab(:,ii) = colnv_tab(:,ii) + (0.5*ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)

          do is = 1, nstep-1
             s = real(is,dp)*ds
             rs = sqrt(r_tab(ii)**2 + s**2)

             call interp(tommisol%r, tommisol%n_H, rs/R_planet, ns)
             coln_tab(ii) = coln_tab(ii) + ns*ds

             call interp(tommisol%r, tommisol%T, rs/R_planet, ts)
             vts = sqrt(rkb*Ts/m_H)
             colnv_tab(:,ii) = colnv_tab(:,ii) + (ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)
          end do
          call interp(tommisol%r, tommisol%n_H, R0/R_planet, ns)
          coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds

          call interp(tommisol%r, tommisol%T, R0/R_planet, ts)
          vts = sqrt(rkb*Ts/m_H)
          colnv_tab(:,ii) = colnv_tab(:,ii) + (0.5*ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)
          !colnv_tab(:,ii) = colnv_tab(:,ii)*staryz_delv

          !write(*,'(2I5,4ES12.3)') ii, nstep, r_tab(ii), s_top, coln_tab(ii), sum(colnv_tab(:,ii))
       end do

       coln_tab(:)    = coln_tab(:)*2.0_dp
       colnv_tab(:,:) = colnv_tab(:,:)*2.0_dp

       
       !
       ! plxyz (add coln between R_planet and R0)
       !
       write(*,'(A)',advance='no') ", plxyz"

       plxyz_colnxy(:,:) = plxyz_colnxy(:,:) * (W/plxyz_delx/plxyz_dely)
       plxyz_colnyz(:,:) = plxyz_colnyz(:,:) * (W/plxyz_dely/plxyz_delz)
       plxyz_colnxz(:,:) = plxyz_colnxz(:,:) * (W/plxyz_delx/plxyz_delz)

       ! 
       MMX1 = floor(-(r0+plxyz_xmin)/plxyz_delx)
       MMX2 = floor( (r0-plxyz_xmin)/plxyz_delx)
       MMY1 = floor(-(r0+plxyz_ymin)/plxyz_dely)
       MMY2 = floor( (r0-plxyz_ymin)/plxyz_dely)
       MMZ1 = floor(-(r0+plxyz_zmin)/plxyz_delz)
       MMZ2 = floor( (r0-plxyz_zmin)/plxyz_delz)

       ! fix plxyz_colnxy
       do mx = MMX1, MMX2
          do my = MMY1, MMY2
             xmin = plxyz_xmin + mx*plxyz_delx
             ymin = plxyz_ymin + my*plxyz_dely
             count = 0
             coln_sum = 0.0_dp
             do ix = 1,nbref
                do iy = 1,nbref
                   xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/real(nbref,dp)
                   yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/real(nbref,dp)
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
             do iy = 1, nbref
                do iz = 1, nbref
                   yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/real(nbref,dp)
                   zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/real(nbref,dp)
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
             do ix = 1, nbref
                do iz = 1, nbref
                   xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/real(nbref,dp)
                   zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/real(nbref,dp)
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
       write(*,'(A)',advance='no') ", staryz"
       
       staryz_coln(:,:)    = staryz_coln(:,:) * (W/staryz_dely/staryz_delz)
       staryz_colnv(:,:,:) = staryz_colnv(:,:,:) * (W/staryz_dely/staryz_delz/staryz_delv)

       MMY1 = max(0, floor(-(r0+staryz_ymin)/staryz_dely))
       MMY2 = min(staryz_ny-1, floor( (r0-staryz_ymin)/staryz_dely))
       MMZ1 = max(0, floor(-(r0+staryz_zmin)/staryz_delz))
       MMZ2 = min(staryz_nz-1, floor( (r0-staryz_zmin)/staryz_delz))

       ! fix staryz_coln
       do my = MMY1, MMY2
          do mz = MMZ1, MMZ2
             ymin = staryz_ymin + my*staryz_dely
             zmin = staryz_zmin + mz*staryz_delz
             count = 0
             coln_sum = 0.0_dp
             colnv_sum(:) = 0.0_dp
             do iy = 1, nbref
                do iz = 1, nbref
                   yc = ymin + (real(iy,dp)-0.5_dp)*staryz_dely/real(nbref,dp)
                   zc = zmin + (real(iz,dp)-0.5_dp)*staryz_delz/real(nbref,dp)
                   r = sqrt(yc**2+zc**2)
                   if ( (r > r_planet) .and. (r < r0) ) then
                      call interp(r_tab, coln_tab, r, coln)
                      coln_sum = coln_sum + coln
                      count = count+1

                      do iv = 1, staryz_nv
                         call interp(r_tab, colnv_tab(iv,:), r, colnv(iv))
                      end do
                      !write(*,'(2I5,3F10.3,100ES12.3)') iy, iz, yc/R_planet, zc/R_planet, r/R_planet, colnv(:)
                      colnv_sum(:) = colnv_sum(:) + colnv(:)
                   end if
                end do
             end do
             if (count == 0) then
                coln = 0.0_dp
                colnv(:) = 0.0_dp
             else
                coln = coln_sum/count
                colnv(:) = colnv_sum(:)/count
             end if
             !write(*,'(I5,I5,4ES12.4)') my, mz, ymin/R_planet, zmin/R_planet, coln, sum(colnv)
             staryz_coln(my+1,mz+1) = staryz_coln(my+1,mz+1) + coln
             staryz_colnv(:,my+1,mz+1) = staryz_colnv(:,my+1,mz+1) + colnv(:)
          end do
       end do

       ! colnvb
       do iv = 1, staryz_nv
          forall(it=1:staryz_nv) ltcdf(it) = (atan((v(it)-vc(iv))/gamma_v) - atan((v(it-1)-vc(iv))/gamma_v))/pi
          !write(*,*) iv, sum(ltcdf)
          do iy = 1, staryz_ny
             do iz = 1, staryz_nz
                staryz_colnvb(iv,iy,iz) = sum( staryz_colnv(:,iy,iz)*ltcdf(:) )
             end do
          end do
       enddo

       ! da
       do my = 1,staryz_ny
          do mz = 1,staryz_nz
             ymin = staryz_ymin + my*staryz_dely
             zmin = staryz_zmin + mz*staryz_delz
             count = 0

             do iy = 1, nbref
                do iz = 1, nbref
                   yc = ymin + (real(iy,dp)-0.5_dp)*staryz_dely/real(nbref,dp)
                   zc = zmin + (real(iz,dp)-0.5_dp)*staryz_delz/real(nbref,dp)
                   rc = sqrt(yc**2+zc**2)
                   if ( (rc > r_planet) .and. (rc < r_star) ) count = count+1
                end do
             end do
             
             staryz_dA(my,mz) = count/real(nbref*nbref,dp)*staryz_dely*staryz_delz/(pi*R_star**2)
          end do
       end do

       !write(*,'(5x,A)') "staryz_trans, staryz_transb"
       do iv = 1, staryz_nv
          staryz_trans_v(iv) = sum( exp(-sigma_v0*staryz_colnv(iv,:,:))*staryz_dA(:,:) )
          staryz_trans_vb(iv) = sum( exp(-sigma_v0*staryz_colnvb(iv,:,:))*staryz_dA )
       end do

       !write(*,'(5x,A)') "staryz_tau_v, staryz_tau_vb"
       do iy = 1, staryz_ny
          do iz = 1, staryz_nz
             staryz_tau_v(iy,iz) = -log(sum(exp(-sigma_v0*staryz_colnv(:,iy,iz)*flux_vc))/sum(flux_vc))
             staryz_tau_vb(iy,iz) = -log(sum(exp(-sigma_v0*staryz_colnvb(:,iy,iz)*flux_vc))/sum(flux_vc))
          end do
       end do
       

!!$       write(*,*) "epsilon_0 = ", epsilon_0 
!!$       write(*,*) "gamma_v = ", gamma_v 
!!$       write(*,*) "sigma_v0 = ", sigma_v0 
       
       !
       ! startran
       !
       write(*,'(A)',advance='no') ", startran"
       
       startran_coln(:,:,:) = startran_coln(:,:,:) * (W/startran_dely/startran_delz)
       startran_colnv(:,:,:,:) = startran_colnv(:,:,:,:) * (W/startran_dely/startran_delz)

       ! fix startran_coln, startran_colnv
       do it = 1, startran_ntrans
          MMY1 = max( floor((startran_ypos(it)-r0-startran_ymin)/startran_dely), 0)
          MMY2 = min( floor((startran_ypos(it)+r0-startran_ymin)/startran_dely), startran_ny-1)
          MMZ1 = max( floor((startran_zpos(it)-r0-startran_zmin)/startran_delz), 0)
          MMZ2 = min( floor((startran_zpos(it)+r0-startran_zmin)/startran_delz), startran_nz-1)
          !write(*,*) MMY1, MMY2, MMZ1, MMZ2

          do my = MMY1, MMY2
             do mz = MMZ1, MMZ2
                ymin = startran_ymin + my*startran_dely
                zmin = startran_zmin + mz*startran_delz
                count = 0
                coln_sum = 0.0_dp
                do iy = 1, nbref
                   do iz = 1, nbref
                      yc = ymin + (real(iy,dp)-0.5_dp)*startran_dely/real(nbref,dp) - startran_ypos(it)
                      zc = zmin + (real(iz,dp)-0.5_dp)*startran_delz/real(nbref,dp) - startran_zpos(it)
                      r = sqrt(yc**2+zc**2)
                      if ( (r > r_planet) .and. (r < r0) ) then
                         call interp(r_tab, coln_tab, r, coln)
                         coln_sum = coln_sum + coln
                         count = count + 1

                         do iv = 1, staryz_nv
                            call interp(r_tab, colnv_tab(iv,:), r, colnv(iv))
                         end do
                         colnv_sum(:) = colnv_sum(:) + colnv(:)
                      end if
                   end do
                end do
                if (count == 0) then
                   coln = 0.0_dp
                   colnv(:) = 0.0_dp
                else
                   coln = coln_sum/count
                   colnv(:) = colnv_sum(:)/count
                end if
                !write(*,'(I5,I5,3ES12.4)') my, mz, ymin/R_planet, zmin/R_planet, coln
                startran_coln(my+1,mz+1,it) = startran_coln(my+1,mz+1,it) + coln
                startran_colnv(:,my+1,mz+1,it) = startran_colnv(:,my+1,mz+1,it) + colnv(:)
             end do
          end do

          !write(*,'(5x,A)') "startran_colnvb, "
          do iv = 1, startran_nv
             forall(it=1:startran_nv) ltcdf(it) = (atan((v(it)-vc(iv))/gamma_v) - atan((v(it-1)-vc(iv))/gamma_v))/pi
             !write(*,*) iv, sum(ltcdf)
             do iy = 1, startran_ny
                do iz = 1, startran_nz
                   temp_colnvb(iv,iy,iz) = sum( startran_colnv(:,iy,iz,it)*ltcdf(:) )
                end do
             end do
          enddo
          !write(*,*) sum(temp_colnvb(:,:,:))/sum(startran_colnv(:,:,:,it))

          !write(*,'(5x,A)') "da, "
          do my = 1,startran_ny
             do mz = 1,startran_nz
                ymin = startran_ymin + my*startran_dely
                zmin = startran_zmin + mz*startran_delz
                count = 0

                do iy = 1, nbref
                   do iz = 1, nbref
                      yc = ymin + (real(iy,dp)-0.5_dp)*startran_dely/real(nbref,dp)
                      zc = zmin + (real(iz,dp)-0.5_dp)*startran_delz/real(nbref,dp)
                      r = sqrt(yc**2+zc**2)
                      yc = ymin + (real(iy,dp)-0.5_dp)*startran_dely/real(nbref,dp) - startran_ypos(it)
                      zc = zmin + (real(iz,dp)-0.5_dp)*startran_delz/real(nbref,dp) - startran_zpos(it)
                      rc = sqrt(yc**2+zc**2)
                      if ( (rc > r_planet) .and. (r < r_star) ) count = count+1
                   end do
                end do

                startran_dA(my,mz,it) = count/real(nbref*nbref,dp)*startran_dely*startran_delz/(pi*R_star**2)
             end do
          end do
          !write(*,*) sum( startran_dA(:,:,it) )

          !write(*,'(5x,A)') "startran_trans, startran_transb"
          do iv = 1, startran_nv
             startran_trans_v(iv,it) = sum( exp(-sigma_v0*startran_colnv(iv,:,:,it))*startran_dA(:,:,it) )
             startran_trans_vb(iv,it) = sum( exp(-sigma_v0*temp_colnvb(iv,:,:))*startran_dA(:,:,it) )
          end do

          !write(*,'(5x,A)') "startran_tau_v, startran_tau_vb"
          do iy = 1, staryz_ny
             do iz = 1, staryz_nz
                startran_tau_v(iy,iz,it) = -log(sum(exp(-sigma_v0*startran_colnv(:,iy,iz,it)*flux_vc))/sum(flux_vc))
                startran_tau_vb(iy,iz,it) = -log(sum(exp(-sigma_v0*temp_colnvb(:,iy,iz)*flux_vc))/sum(flux_vc))
             end do
          end do

       end do

       deallocate( v, vc, ltcdf, flux_vc )

    end if

    write(*,*) ""

  end subroutine scale_results












!!$ ****************************************************************************
!!$
!!$                             read/write results
!!$
!!$ ****************************************************************************


  !>  \brief read in results from file (for initial profile)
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
       if (present(groupname)) then
          call read_results_hdf(filename, groupname)
       else
          call read_results_hdf(filename, "final")
       end if

    else if (filename((len-3):len) == ".txt") then

       write(*,*) "reading from txt file"
       call read_results_txt()
    end if

  end subroutine read_results


  !>  \brief write results to a file
  subroutine write_results(filename, groupname, all_views)

    character(len=*), intent(in) :: filename   !< the filename
    character(len=*), intent(in) :: groupname   !< the subgroup (in case of hdf5 file)
    
    logical, intent(in) :: all_views   !< if .false., only do plrtp

    integer :: len

    len = len_trim(filename)
    !write(*,*) "len = ", len
    !write(*,*) filename

    if (filename((len-2):len) == ".h5") then

       call write_results_hdf(filename, groupname, all_views)

    else if (filename((len-3):len) == ".txt") then

       write(*,*) "writing to txt file"
       call write_results_txt()

    end if

  end subroutine write_results


  !>  \brief init density and temperature from tommi solution
  subroutine init_from_tommi()

    use ExtFiles, only: Sol1Dstruct, ReadTommiSol
    use subs, only: interp
    use constants, only: rkb, amu

    type(Sol1Dstruct) :: tommisol
    
    real(dp) :: x(3), r, xs(3), rs, theta, phi
    real(dp) :: ntemp, ttemp, vt, vc(stsec_nv)
    integer :: ir, it, ip, iv

    !
    call zero_sums()
    call zero_results()

    call ReadTommiSol(tommisol)

    !
    do ir = 1, plrtp_nr
       r = (r0 + real(ir-1,dp)*plrtp_delr)/R_planet
       if (r <= tommisol%r(tommisol%nlev)) then
          call interp(tommisol%r, tommisol%n_H, r, ntemp)
          plrtp_n(ir,:,:) = ntemp
          call interp(tommisol%r, tommisol%T, r, ttemp)
          plrtp_t(ir,:,:,:) = ttemp
       else
          ntemp = tommisol%n_H(tommisol%nlev)*(tommisol%r(tommisol%nlev)/r)**2
          plrtp_n(ir,:,:) = ntemp
          ttemp = tommisol%T(tommisol%nlev)*(tommisol%r(tommisol%nlev)/r)
          plrtp_t(ir,:,:,:) = ttemp
       end if
    end do

    !
    do iv = 1, stsec_nv
       vc(iv) = stsec_vmin + (real(iv,dp)-0.5_dp)*stsec_delv
    end do
    
    !
    do ir = 1, stsec_nr
       rs = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
       do it = 1, stsec_ntheta
          theta = stsec_thetamin + (real(it,dp)-0.5_dp)*stsec_deltheta
          do ip = 1, stsec_nphi
             phi = stsec_phimin + (real(ip,dp)-0.5_dp)*stsec_delphi
             xs(1) = rs*sin(theta)*cos(phi)
             xs(2) = rs*sin(theta)*sin(phi)
             xs(3) = rs*cos(theta)
             x(1) = xs(1) - R_orbit
             x(2) = xs(2)
             x(3) = xs(3)
             r = sqrt(x(1)*x(1) + x(2)*x(2) + x(3)*x(3))
             r = r/R_planet
             if (r <= tommisol%r(1)) then
                stsec_n(ir,it,ip) = 1.0e50_dp
                
                ttemp = tommisol%T(1)
                vt = sqrt(rkb*ttemp/amu)
                stsec_nvx(:,ir,it,ip) = stsec_n(ir,it,ip)*(vt/sqrt(2.0_dp*pi))*exp(-0.5_dp*(vc/vt)**2)
                
             elseif (r <= tommisol%r(tommisol%nlev)) then
                call interp(tommisol%r, tommisol%n_H, r, ntemp)
                stsec_n(ir,it,ip) = ntemp
                
                call interp(tommisol%r, tommisol%T, r, ttemp)
                vt = sqrt(rkb*ttemp/amu)
                stsec_nvx(:,ir,it,ip) = stsec_n(ir,it,ip)*(vt/sqrt(2.0_dp*pi))*exp(-0.5_dp*(vc/vt)**2)
                
             else
                ntemp = tommisol%n_H(tommisol%nlev)*(tommisol%r(tommisol%nlev)/r)**2
                stsec_n(ir,it,ip) = ntemp
                
                ttemp = tommisol%T(tommisol%nlev)
                vt = sqrt(rkb*ttemp/amu)
                stsec_nvx(:,ir,it,ip) = stsec_n(ir,it,ip)*(1.0_dp/vt/sqrt(2.0_dp*pi))*exp(-0.5_dp*(vc/vt)**2)
                
             end if
          end do
       end do
    end do
    
  end subroutine init_from_tommi


  subroutine sim_tommi()

    use constants, only: rkb, amu
    use ExtFiles, only: Sol1Dstruct, ReadTommiSol
    use subs, only: interp

    type(Sol1Dstruct) :: tommisol
    real(dp), allocatable :: coln_tab(:), colnv_tab(:,:), vc(:)
    real(dp) :: tommisol_rmax

    integer :: iv, ii, nstep, is
    real(dp) :: s_top, ds, ns, ts, vts, s, rs

    integer :: mx, my, mz, ix, iy, iz, count
    real(dp) :: xmin, ymin, zmin, xc, yc, zc, r, coln, coln_sum, colnv(staryz_nv), colnv_sum(staryz_nv)

    call ReadTommiSol(tommisol)
    tommisol%r(1) = 1.0_dp
    tommisol%r = tommisol%r*R_planet

    allocate( coln_tab(tommisol%nlev), colnv_tab(staryz_nv, tommisol%nlev), vc(staryz_nv))
    coln_tab(:) = 0.0_dp
    colnv_tab(:,:) = 0.0_dp
    forall(iv = 1:staryz_nv) vc(iv) = staryz_vmin + (real(iv,dp)-0.5_dp)*staryz_delv
    tommisol_rmax = tommisol%r(tommisol%nlev)

    write(*,*) "make coln_tab and colnv_tab"
    do ii = 1, tommisol%nlev-1
       ! set up
       s_top = sqrt(tommisol_rmax**2 - tommisol%r(ii)**2)
       nstep = ceiling(s_top/1.0e6_dp)
       ds = s_top/real(nstep)

       ! trapezoidal
       call interp(tommisol%r, tommisol%n_H, tommisol%r(ii), ns)
       coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds

       call interp(tommisol%r, tommisol%T, tommisol%r(ii), ts)
       vts = sqrt(rkb*Ts/amu)
       colnv_tab(:,ii) = colnv_tab(:,ii) + (0.5*ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)

       do is = 1, nstep-1
          s = real(is,dp)*ds
          rs = sqrt(tommisol%r(ii)**2 + s**2)

          call interp(tommisol%r, tommisol%n_H, rs, ns)
          coln_tab(ii) = coln_tab(ii) + ns*ds

          call interp(tommisol%r, tommisol%T, rs, ts)
          vts = sqrt(rkb*Ts/amu)
          colnv_tab(:,ii) = colnv_tab(:,ii) + (ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)
       end do
       
       !call interp(tommisol%r, tommisol%n_H, R0/R_planet, ns)
       ns = tommisol%n_h(tommisol%nlev)
       coln_tab(ii) = coln_tab(ii) + 0.5_dp*ns*ds

       !call interp(tommisol%r, tommisol%T, R0/R_planet, ts)
       ts = tommisol%T(tommisol%nlev)
       vts = sqrt(rkb*Ts/amu)
       colnv_tab(:,ii) = colnv_tab(:,ii) + (0.5*ns*ds/sqrt(2.0_dp*pi)/vts)*exp(-0.5_dp*(vc(:)/vts)**2)
       !colnv_tab(:,ii) = colnv_tab(:,ii)*staryz_delv

!!$       write(*,'(2I5,2F10.4,F12.1,4ES12.3)') ii, nstep, tommisol%r(ii)/R_planet, s_top/R_planet, &
!!$            tommisol%T(ii), coln_tab(ii), sum(colnv_tab(:,ii))*staryz_delv
    end do

    coln_tab(:)    = coln_tab(:)*2.0_dp
    colnv_tab(:,:) = colnv_tab(:,:)*2.0_dp



    !
    ! plxyz (add coln between R_planet and R0)
    !
    write(*,'(5x,A)') "plxyz_colnxy, plxyz_colnyz, plxyz_colnxz"

    ! fix plxyz_colnxy
    do mx = 1, plxyz_nx
       do my = 1, plxyz_ny
          xmin = plxyz_xmin + mx*plxyz_delx
          ymin = plxyz_ymin + my*plxyz_dely
          count = 0
          coln_sum = 0.0_dp
          do ix = 1,20
             do iy = 1,20
                xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/20.0_dp
                yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/20.0_dp
                r = sqrt(xc**2+yc**2)
                if ( (r > r_planet) .and. (r < tommisol_rmax) ) then
                   call interp(tommisol%r, coln_tab, r, coln)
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
    do my = 1, plxyz_ny
       do mz = 1, plxyz_nz
          ymin = plxyz_ymin + my*plxyz_dely
          zmin = plxyz_zmin + mz*plxyz_delz
          count = 0
          coln_sum = 0.0_dp
          do iy = 1,20
             do iz = 1,20
                yc = ymin + (real(iy,dp)-0.5_dp)*plxyz_dely/20.0_dp
                zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/20.0_dp
                r = sqrt(yc**2+zc**2)
                if ( (r > r_planet) .and. (r < tommisol_rmax) ) then
                   call interp(tommisol%r, coln_tab, r, coln)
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
    do mx = 1, plxyz_nx
       do mz = 1, plxyz_nz
          xmin = plxyz_xmin + mx*plxyz_delx
          zmin = plxyz_zmin + mz*plxyz_delz
          count = 0
          coln_sum = 0.0_dp
          do ix = 1,20
             do iz = 1,20
                xc = xmin + (real(ix,dp)-0.5_dp)*plxyz_delx/20.0_dp
                zc = zmin + (real(iz,dp)-0.5_dp)*plxyz_delz/20.0_dp
                r = sqrt(xc**2+zc**2)
                if ( (r > r_planet) .and. (r < tommisol_rmax) ) then
                   call interp(tommisol%r, coln_tab, r, coln)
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
    !  staryz
    !
    write(*,'(5x,A)') "staryz_coln, staryz_colnv"

    ! fix staryz_coln
    do my = 1, staryz_ny
       if (mod(my,10)==0) write(*,*) my
       do mz = 1, staryz_nz
          ymin = staryz_ymin + my*staryz_dely
          zmin = staryz_zmin + mz*staryz_delz
          count = 0
          coln_sum = 0.0_dp
          colnv_sum(:) = 0.0_dp
          do iy = 1,4
             do iz = 1,4
                yc = ymin + (real(iy,dp)-0.5_dp)*staryz_dely/4.0_dp
                zc = zmin + (real(iz,dp)-0.5_dp)*staryz_delz/4.0_dp
                r = sqrt(yc**2+zc**2)
                if ( (r > r_planet) .and. (r < tommisol_rmax) ) then
                   call interp(tommisol%r, coln_tab, r, coln)
                   coln_sum = coln_sum + coln
                   count = count+1

                   do iv = 1, staryz_nv
                      call interp(tommisol%r, colnv_tab(iv,:), r, colnv(iv))
                   end do
                   !write(*,'(2I5,3F10.3,100ES12.3)') iy, iz, yc/R_planet, zc/R_planet, r/R_planet, colnv(:)
                   colnv_sum(:) = colnv_sum(:) + colnv(:)
                end if
             end do
          end do
          if (count == 0) then
             coln = 0.0_dp
             colnv(:) = 0.0_dp
          else
             coln = coln_sum/count
             colnv(:) = colnv_sum(:)/count
             !write(*,'(100ES12.3)') colnv_sum(:)
             !write(*,'(100ES12.3)') colnv(:)
             !stop
          end if
          !write(*,'(I5,I5,4ES12.4)') my, mz, ymin/R_planet, zmin/R_planet, coln, sum(colnv)
          staryz_coln(my+1,mz+1) = staryz_coln(my+1,mz+1) + coln
          staryz_colnv(:,my+1,mz+1) = staryz_colnv(:,my+1,mz+1) + colnv(:)
       end do
    end do
       
  end subroutine sim_tommi


  !>  \brief writes result to an hdf5 file
  subroutine write_results_hdf(filename, groupname, all_views)

    use hdf5_utils
    use params, only: N_particles, dt, F_ion, w_orbit


    character(len=*), intent(in) :: filename              !< the filename
    character(len=*), intent(in) :: groupname   !< the subgroup name
    logical, intent(in) :: all_views   !< if .false., only do plrtp

    integer(HID_T) :: file_id, group_id, loc_id

    ! bin edges
    real(dp), allocatable :: r(:), theta(:), phi(:), x(:), y(:), z(:), v(:)
    integer :: ii


    !
    ! open file and group
    !

    if (len_trim(groupname) > 0) then
       write(*,*) "writing results to hdf file " // trim(filename) // "/" // trim(groupname)
    else
       write(*,*) "writing results to hdf file " // trim(filename)
    end if

    ! open file
    call hdf_open_file(file_id,  filename, STATUS='OLD', ACTION='WRITE')

    ! open group
    if (len_trim(groupname) > 0) then
       if (hdf_exists(file_id, groupname)) then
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
    call hdf_write_attribute(loc_id, "", "N_particles", N_particles)
    call hdf_write_attribute(loc_id, "", "dt", dt)
    call hdf_write_attribute(loc_id, "", "F_ion", F_ion)
    
    call hdf_write_attribute(loc_id, "", "R_planet", R_planet)
    call hdf_write_attribute(loc_id, "", "R_star", R_star)
    call hdf_write_attribute(loc_id, "", "R_orbit", R_orbit)
    call hdf_write_attribute(loc_id, "", "w_orbit", w_orbit)
    call hdf_write_attribute(loc_id, "", "vt0", vt0)

    !
    ! write out plrtp group
    !

    ! create group
    call hdf_create_group(loc_id, "plrtp")

    ! write r, theta, phi
    allocate( r(0:plrtp_nr), theta(0:plrtp_ntheta), phi(0:plrtp_nphi) )
    forall (ii = 0:plrtp_nr)         r(ii) = r0 + real(ii,dp)*plrtp_delr
    forall (ii = 0:plrtp_ntheta) theta(ii) = real(ii,dp)*plrtp_deltheta
    forall (ii = 0:plrtp_nphi)     phi(ii) = real(ii,dp)*plrtp_delphi - pi
    call hdf_write_dataset(loc_id, "plrtp/r", r)
    call hdf_write_dataset(loc_id, "plrtp/theta", theta)
    call hdf_write_dataset(loc_id, "plrtp/phi", phi)
    deallocate( r, theta, phi )

    ! write datasets: plrtp_n, plrtp_v, plrtp_t
    call hdf_write_dataset(loc_id, "plrtp/n", plrtp_n)
    call hdf_write_dataset(loc_id, "plrtp/v", plrtp_v)
    call hdf_write_dataset(loc_id, "plrtp/T", plrtp_t)

!!$    ! write vs, plrtp_vs 
!!$    allocate( v(0:plrtp_nvs) )
!!$    forall (ii = 0:plrtp_nvs) v(ii) = plrtp_vsmin + real(ii,dp)*plrtp_delvs
!!$    call hdf_write_dataset(loc_id, "plrtp/vs_grid", v)
!!$    deallocate( v )
!!$    call hdf_write_dataset(loc_id, "plrtp/vs", plrtp_vs)

    
    !
    ! write out stsec group
    !

    ! create group
    call hdf_create_group(loc_id, "stsec")

    ! write r, theta, phi
    allocate( r(0:stsec_nr), theta(0:stsec_ntheta), phi(0:stsec_nphi), v(0:stsec_nv) )
    forall (ii = 0:stsec_nr)         r(ii) = stsec_rmin     + real(ii,dp)*stsec_delr
    forall (ii = 0:stsec_ntheta) theta(ii) = stsec_thetamin + real(ii,dp)*stsec_deltheta
    forall (ii = 0:stsec_nphi)     phi(ii) = stsec_phimin   + real(ii,dp)*stsec_delphi
    forall (ii = 0:stsec_nv)         v(ii) = stsec_vmin     + real(ii,dp)*stsec_delv
    call hdf_write_dataset(loc_id, "stsec/r", r)
    call hdf_write_dataset(loc_id, "stsec/theta", theta)
    call hdf_write_dataset(loc_id, "stsec/phi", phi)
    call hdf_write_dataset(loc_id, "stsec/v", v)
    deallocate( r, theta, phi, v )

    ! write datasets: stsec_n
    call hdf_write_dataset(loc_id, "stsec/n", stsec_n)
    call hdf_write_dataset(loc_id, "stsec/nv", stsec_nvx)


    
    ! stop here for quick sims
    if (all_views .eqv. .true.) then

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

       ! create group
       call hdf_create_group(loc_id, "staryz")

       ! write y, z
       allocate( y(0:staryz_ny), z(0:staryz_nz), v(0:staryz_nv) )
       forall (ii = 0:staryz_ny) y(ii) = staryz_ymin + real(ii,dp)*staryz_dely
       forall (ii = 0:staryz_nz) z(ii) = staryz_zmin + real(ii,dp)*staryz_delz
       forall (ii = 0:staryz_nv) v(ii) = staryz_vmin + real(ii,dp)*staryz_delv
       call hdf_write_dataset(loc_id, "staryz/y", y)
       call hdf_write_dataset(loc_id, "staryz/z", z)
       call hdf_write_dataset(loc_id, "staryz/v", v)
       deallocate( y, z, v )

       ! write datasets: staryz_colnyz
       call hdf_write_dataset(loc_id, "staryz/coln", staryz_coln)
       call hdf_write_dataset(loc_id, "staryz/colnv", staryz_colnv)
       call hdf_write_dataset(loc_id, "staryz/colnvb", staryz_colnvb)

       call hdf_write_dataset(loc_id, "staryz/dA", staryz_dA)

       call hdf_write_dataset(loc_id, "staryz/trans_v", staryz_trans_v)
       call hdf_write_dataset(loc_id, "staryz/trans_vb", staryz_trans_vb)

       call hdf_write_dataset(loc_id, "staryz/tau_v", staryz_tau_v)
       call hdf_write_dataset(loc_id, "staryz/tau_vb", staryz_tau_vb)


       !
       ! write out startran group
       !

       ! create group
       call hdf_create_group(loc_id, "startran")

       ! write y, z
       allocate( y(0:startran_ny), z(0:startran_nz), v(0:startran_nv) )
       forall (ii = 0:startran_ny) y(ii) = startran_ymin + real(ii,dp)*startran_dely
       forall (ii = 0:startran_nz) z(ii) = startran_zmin + real(ii,dp)*startran_delz
       forall (ii = 0:startran_nv) v(ii) = startran_vmin + real(ii,dp)*startran_delv
       call hdf_write_dataset(loc_id, "startran/y", y)
       call hdf_write_dataset(loc_id, "startran/z", z)
       call hdf_write_dataset(loc_id, "startran/v", v)
       deallocate( y, z, v )

       ! write datasets: startran_colnyz
       call hdf_write_dataset(loc_id, "startran/ntrans", startran_ntrans)
       call hdf_write_dataset(loc_id, "startran/theta", startran_theta)
       call hdf_write_dataset(loc_id, "startran/ypos", startran_ypos)
       call hdf_write_dataset(loc_id, "startran/zpos", startran_zpos)
       call hdf_write_dataset(loc_id, "startran/coln", startran_coln)
!!$    call hdf_write_dataset(loc_id, "startran/colnv", startran_colnv)

       call hdf_write_dataset(loc_id, "startran/dA", startran_dA)

       call hdf_write_dataset(loc_id, "startran/trans_v", startran_trans_v)
       call hdf_write_dataset(loc_id, "startran/trans_vb", startran_trans_vb)

       call hdf_write_dataset(loc_id, "startran/tau_v", startran_tau_v)
       call hdf_write_dataset(loc_id, "startran/tau_vb", startran_tau_vb)


    end if


    if (len_trim(groupname) > 0) then
       call hdf_close_group(group_id)
    end if

    !
    ! close file
    !
    call hdf_close_file(file_id)

  end subroutine write_results_hdf


  !>  \brief read results from an hdf5 file
  !>  \todo fill in
  subroutine read_results_hdf(filename, groupname)

    use hdf5_utils

    character(len=*), intent(in) :: filename
    character(len=*), optional, intent(in) :: groupname

    integer(HID_T) :: file_id, group_id, loc_id

    !
    ! open file and group
    !

    if (len_trim(groupname) > 0) then
       write(*,*) "writing results to hdf file " // trim(filename) // "/" // trim(groupname)
    else
       write(*,*) "writing results to hdf file " // trim(filename)
    end if

    ! open file
    call hdf_open_file(file_id,  filename, STATUS='OLD', ACTION='WRITE')

    ! open group
    if (len_trim(groupname) > 0) then
       if (hdf_exists(file_id, groupname)) then
          call hdf_open_group(file_id, groupname, group_id)
       else
          call hdf_create_group(file_id, groupname)
          call hdf_open_group(file_id, groupname, group_id)
       endif
       loc_id = group_id   ! will write to the group
    else
       loc_id = file_id   ! otherwise write to file root
    end if

    
    ! read datasets: plrtp_n, plrtp_v, plrtp_t
    call hdf_read_dataset(loc_id, "plrtp/n", plrtp_n)
    call hdf_read_dataset(loc_id, "plrtp/v", plrtp_v)
    call hdf_read_dataset(loc_id, "plrtp/T", plrtp_t)

    
    ! read datasets: stsec_n
    call hdf_read_dataset(loc_id, "stsec/n", stsec_n)
    call hdf_read_dataset(loc_id, "stsec/nv", stsec_nvx)


  end subroutine read_results_hdf



  !>  \brief write results to a text file
  !>  \todo
  !>   - document the files
  !>   - incorporate groupname
  !>   - c-order vs fortran-order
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
!!$    write(201,'(I10)') plrtp_nvs
!!$    write(201,'(ES15.7)') plrtp_vsmax 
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

!!$    !
!!$    open(UNIT=220, file = '../data/results_cell_hist_vs.txt') 
!!$    do ir = 1, plrtp_nr
!!$       do it = 1, plrtp_ntheta
!!$          do ip = 1, plrtp_nphi
!!$             write(220,'(1000ES15.7)') plrtp_vs(ir,it,ip,:)
!!$          enddo
!!$       enddo
!!$    enddo
!!$    close(UNIT=220)


!!$    !
!!$    open(UNIT=221, file = '../data/staryz_vx.txt') 
!!$    write(221,'(1000ES15.7)') staryz_colnv(:)
!!$    close(UNIT=221)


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


  !>  \brief read results from a text file
  !>  \todo document better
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

!!$    inquire( FILE='./data/results_cell_hist_vs.txt', EXIST=OK )
!!$    !write(*,*) OK
!!$    if (plrtp_nvs == nv_p .AND. OK) then
!!$       !
!!$       write(*,*) "reading hist_vs"
!!$       open(UNIT=220, file = './data/results_cell_hist_vs.txt') 
!!$       do ir = 1, plrtp_nr
!!$          do it = 1, plrtp_ntheta
!!$             do ip = 1, plrtp_nphi
!!$                read(220,'(1000ES15.7)') plrtp_vs(ir,it,ip,:)
!!$             enddo
!!$          enddo
!!$       enddo
!!$       close(UNIT=220)
!!$    else
!!$       write(*,*) "stop due to nv or vmax"
!!$       plrtp_vs(:,:,:,:) = 0.0_dp
!!$       !stop
!!$       !call MPI_Abort(MPI_COMM_WORLD, ierr)
!!$    endif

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


  !>  \brief zeros the counting arrays
  subroutine zero_sums()

    plrtp_sums_n(:,:,:) = 0
    plrtp_sums_v(:,:,:,:) = 0
    plrtp_sums_v2(:,:,:,:) = 0

    stsec_sums_n(:,:,:) = 0
    stsec_sums_nvx(:,:,:,:) = 0

    plxyz_sums_colnxy(:,:) = 0
    plxyz_sums_colnyz(:,:) = 0
    plxyz_sums_colnxz(:,:) = 0

    staryz_sums_coln(:,:) = 0
    staryz_sums_colnv(:,:,:) = 0

    startran_sums_coln(:,:,:) = 0
    startran_sums_colnv(:,:,:,:) = 0

  end subroutine zero_sums


  !>  \brief zeros the result arrays
  subroutine zero_results()

    plrtp_n(:,:,:) = 0.0_dp
    plrtp_v(:,:,:,:) = 0.0_dp
    plrtp_v2(:,:,:,:) = 0.0_dp
    plrtp_t(:,:,:,:) = 0.0_dp

    stsec_n(:,:,:) = 0.0_dp
    stsec_nvx(:,:,:,:) = 0.0_dp
    
    plxyz_colnxy(:,:) = 0.0_dp
    plxyz_colnyz(:,:) = 0.0_dp
    plxyz_colnxz(:,:) = 0.0_dp

    staryz_coln(:,:) = 0.0_dp
    staryz_colnv(:,:,:) = 0.0_dp

    startran_coln(:,:,:) = 0.0_dp
    startran_colnv(:,:,:,:) = 0.0_dp

  end subroutine zero_results


  !>  \brief returns cell indices for given x,r
  subroutine locate_plrtp_index(x, r, indr, indt, indp)

    real(dp), intent(in) :: x(3)   !< position relative to planet
    real(dp), intent(in) :: r      !< distance from planet center
    integer, intent(out) :: indr   !< r index in array
    integer, intent(out) :: indt   !< theta index in array
    integer, intent(out) :: indp   !< phi index in array

    real(dp) :: theta, phi

    ! get cell index
    theta = acos(x(3)/r)
    phi = atan2(x(2),x(1))

!!$    indr = ceiling((r-r0)/plrtp_delr)
!!$    if (theta .eq. 0.0_dp) then
!!$       indt = 1
!!$    else
!!$       indt = ceiling(theta/plrtp_deltheta)
!!$    end if
!!$    indp = ceiling((phi+pi)/plrtp_delphi)

    
    if ( (r > R0) .and. (r < RT) ) then
       indr = ceiling((r-r0)/plrtp_delr)
    else
       indr = -1
    endif
    
    indt = ceiling(theta/plrtp_deltheta)

    indp = ceiling((phi+pi)/plrtp_delphi)


  end subroutine locate_plrtp_index


  !>  \brief returns cell indices for given xs, rs
  !>
  !>  if r, theta, or phi is out of range, then return -1 for that index
  subroutine locate_stsec_index(xs, rs, indr, indt, indp)

    real(dp), intent(in) :: xs(3)   !< position relative to planet
    real(dp), intent(in) :: rs      !< distance from planet center
    integer, intent(out) :: indr    !< r index in array
    integer, intent(out) :: indt    !< theta index in array
    integer, intent(out) :: indp    !< phi index in array

    real(dp) :: theta, phi

    ! get cell index
    theta = acos(xs(3)/rs)
    phi = atan2(xs(2), xs(1))

    if ( (rs > stsec_rmin) .and. (rs < stsec_rmax) ) then
       indr = ceiling((rs-stsec_rmin)/stsec_delr)
    else
       indr = -1
    endif

    if ( (theta > stsec_thetamin) .and. (theta < stsec_thetamax) ) then
       indt = ceiling((theta-stsec_thetamin)/stsec_deltheta)
    else
       indt = -1
    endif

    if ( (phi > stsec_phimin) .and. (phi < stsec_phimax) ) then
       indp = ceiling((phi-stsec_phimin)/stsec_delphi)
    else
       indp = -1
    endif

  end subroutine locate_stsec_index

end module regnum
