MODULE domus

  use constants, only: dp

  !USE params

  IMPLICIT NONE

  ! cell grid properties
  INTEGER, PARAMETER :: nr = 400, ntheta = 19, nphi = 36

  DOUBLE PRECISION :: delr, deltheta, delphi

  DOUBLE PRECISION :: cell_rb(0:nr)
  DOUBLE PRECISION :: cell_volume(nr,ntheta,nphi)

  ! density, velocity, temperate by cell
  INTEGER :: sums_n(nr,ntheta,nphi)
  DOUBLE PRECISION :: sums_v(nr,ntheta,nphi,3), sums_v2(nr,ntheta,nphi,3)

  DOUBLE PRECISION :: res_n(nr,ntheta,nphi)
  DOUBLE PRECISION :: res_v(nr,ntheta,nphi,3), res_v2(nr,ntheta,nphi,3)
  DOUBLE PRECISION :: res_t(nr,ntheta,nphi,4)


  ! column grid properties
  INTEGER, PARAMETER :: nx = 400, ny = 400, nz = 160

  DOUBLE PRECISION :: xmin, xmax, ymin, ymax, zmin, zmax
  DOUBLE PRECISION :: delx, dely, delz

  INTEGER :: sums_nxy(nx,ny)
  DOUBLE PRECISION :: res_nxy(nx,ny)


  ! velocity histograms by cell
  INTEGER, PARAMETER :: nv = 40
  DOUBLE PRECISION :: vmin, vmax, delv

  INTEGER :: sums_hist_vs(nr,ntheta,nphi,nv)
  DOUBLE PRECISION :: res_hist_vs(nr,ntheta,nphi,nv)

!!$  INTEGER :: sums_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !INTEGER :: sums_hist_v(nv, nv, nv, nr,ntheta,nphi)
!!$
!!$  DOUBLE PRECISION :: res_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !DOUBLE PRECISION :: res_hist_v(nv, nv, nr,ntheta,nphi)


  
  INTEGER :: sums_hist_vx(nv)
  DOUBLE PRECISION :: res_hist_vx(nv)


  
CONTAINS

  SUBROUTINE init_domus()

    USE constants, ONLY: pi
    USE params, ONLY: dt, r0, rt, vt0, r_orbit
    
    INTEGER :: ir, it, ip

    CALL zero_sums()
    CALL zero_results()

    ! set up spherical cell based grid
    delr = (rt-r0)/nr
    deltheta = pi/ntheta
    delphi = 2.0d0*pi/nphi

    DO ir = 0,nr
       cell_rb(ir) = r0 + DBLE(ir)*delr
    ENDDO

    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             cell_volume(ir,it,ip) = (cell_rb(ir)**3-cell_rb(ir-1)**3)*&
                  (cos(DBLE(it-1)*deltheta)-cos(DBLE(it)*deltheta))*delphi/3.0d0
          ENDDO
       ENDDO
    ENDDO
    write(*,*) minval(cell_volume), maxval(cell_volume)

    write(*,*) ""
    write(*,*) " vt*dt/dr = ", vt0*dt/(delr)
    write(*,*) " vt*dt/(r*dtheta) = ", vt0*dt/(r0*deltheta)
    write(*,*) " vt*dt/(r*sin(theta)*dphi) = ", vt0*dt/(r0*sin(deltheta)*delphi)


    !
    !
    !
    xmin = -3.5d0*R_orbit
    xmax = 1.5d0*R_orbit
    ymin = -2.5d0*R_orbit
    ymax = 2.5*R_orbit
    zmin = -R_orbit
    zmax = R_orbit

    delx = (xmax-xmin)/nx
    dely = (ymax-ymin)/ny
    delz = (zmax-zmin)/nz

    WRITE(*,*) xmin, xmax
    WRITE(*,*) ymin, ymax
    WRITE(*,*) zmin, zmax

    !
    !
    !
    delv = 0.5d0*vt0
    vmax = delv*(nv/2.0d0)
    vmin = -vmax


  END SUBROUTINE init_domus


  SUBROUTINE zero_sums()
    
    sums_n(:,:,:) = 0
    sums_v(:,:,:,:) = 0
    sums_v2(:,:,:,:) = 0

    sums_nxy(:,:) = 0

!!$    sums_hist_vi(:,:,:,:,:) = 0
    sums_hist_vs(:,:,:,:) = 0

    sums_hist_vx(:) = 0

  END SUBROUTINE zero_sums


  SUBROUTINE zero_results()
    
    res_n(:,:,:) = 0.0d0
    res_v(:,:,:,:) = 0.0d0
    res_v2(:,:,:,:) = 0.0d0
    res_t(:,:,:,:) = 0.0d0

    res_nxy(:,:) = 0.0d0

!!$    res_hist_vi(:,:,:,:,:) = 0.0d0
    res_hist_vs(:,:,:,:) = 0.0d0

    res_hist_vx(:) = 0.0d0

  END SUBROUTINE zero_results


  !
  ! locate_cell_index - returns cell indices for given x,r
  !
  SUBROUTINE locate_cell_index(x,r,indr,indt,indp)
    
    USE constants, ONLY: pi
    USE params, ONLY: r0

    DOUBLE PRECISION, INTENT(IN) :: x(3), r
    INTEGER, INTENT(OUT) :: indr, indt, indp

    DOUBLE PRECISION :: theta, phi

    ! get cell index
    theta = acos(x(3)/r)
    phi = atan2(x(2),x(1))

    indr = ceiling((r-r0)/delr)
    IF (theta .eq. 0.0d0) THEN
       indt = 1
    ELSE
       indt = ceiling(theta/deltheta)
    END if
    indp = ceiling((phi+pi)/delphi)

  END SUBROUTINE locate_cell_index


  !
  ! increment_sums - updates sum arrays, done every step
  !
  SUBROUTINE increment_sums(x,v,r,xs,rs)


    USE params, ONLY: r0, rt, r_planet, r_star

    USE subs, ONLY: Vxyz_to_Vrtp

    DOUBLE PRECISION, INTENT(IN) :: x(3), v(3), r, xs(3), rs

    INTEGER :: indr, indt, indp

    INTEGER :: indx, indy, indz

    INTEGER :: indv
!!$    INTEGER :: ii,indvs(3)
    DOUBLE PRECISION :: vtemp(3), rho

    
    IF (r .gt. r0 .and. r .lt. rt) THEN

       CALL locate_cell_index(x,r,indr,indt,indp)

       vtemp = Vxyz_to_Vrtp(v,x)

       !
       ! cell sums
       !
       sums_n(indr,indt,indp)    = sums_n(indr,indt,indp) + 1
       sums_v(indr,indt,indp,:)  = sums_v(indr,indt,indp,:) + vtemp
       sums_v2(indr,indt,indp,:) = sums_v2(indr,indt,indp,:) + vtemp**2

       
       !
       ! velocity histograms
       !
       indv = ceiling((dot_product(v,xs)/rs-vmin)/delv)
       IF (indv .ge. 1 .and. indv .le. nv) THEN
          sums_hist_vs(indr,indt,indp,indv) = sums_hist_vs(indr,indt,indp,indv) + 1
       ENDIF
       
!!$       IF (ALL(abs(vtemp(:)) .le. vmax)) THEN
!!$          FORALL(ii=1:3) indvs(ii) = ceiling((vtemp(ii)+vmax)/delv)
!!$          FORALL(ii=1:3) sums_hist_vi(indr,indt,indp, ii,indvs(ii)) = &
!!$               sums_hist_vi(indr,indt,indp, ii,indvs(ii)) + 1
!!$          !sums_hist_v(indvs(1),indvs(2),indvs(3), indr,indt,indp) = &
!!$          !     sums_hist_v(indv(1),indv(2),indv(3), indr,indt,indp) + 1
!!$       ENDIF

    ENDIF


    !
    ! column sums
    !
    indx = ceiling((x(1)-xmin)/delx)
    indy = ceiling((x(2)-ymin)/dely)
    indz = ceiling((x(3)-zmin)/delz)

    IF (x(1) .gt. xmin .and. x(1) .lt. xmax .and. x(2) .gt. ymin .and. x(2) .lt. ymax) THEN
       sums_nxy(indx,indy) = sums_nxy(indx,indy) + 1
    ENDIF




    !
    ! line of sight veloxity histogram
    !
    rho = sqrt(x(2)**2+x(3)**2)

    IF (rho .gt. r_planet .and. rho .lt. r_star) THEN
       indv = ceiling((v(1)-vmin)/delv)
       IF (indv .ge. 1 .and. indv .le. nv) THEN
          sums_hist_vx(indv) = sums_hist_vx(indv) + 1
       ENDIF
    ENDIF

  END SUBROUTINE increment_sums




  SUBROUTINE add_sums_to_results(weight)

    DOUBLE PRECISION, INTENT(IN) :: weight

    res_n(:,:,:) = res_n(:,:,:) + DBLE(sums_n(:,:,:))*weight
    res_v(:,:,:,:) = res_v(:,:,:,:) + sums_v(:,:,:,:)*weight
    res_v2(:,:,:,:) = res_v2(:,:,:,:) + sums_v2(:,:,:,:)*weight

    res_nxy(:,:) = res_nxy(:,:) + sums_nxy(:,:)*weight

!!$    res_hist_vi(:,:, :,:,:)  = res_hist_vi(:,:, :,:,:)  + DBLE(sums_hist_vi(:,:, :,:,:))*weight
!!$    !res_hist_v(:,:,:, :,:,:) = res_hist_v(:,:,:, :,:,:) + DBLE(sums_hist_v(:,:,:, :,:,:))*weight
    
    res_hist_vs(:,:,:,:) = res_hist_vs(:,:,:,:) + DBLE(sums_hist_vs(:,:,:,:))*weight
    res_hist_vx(:) = res_hist_vx(:) + DBLE(sums_hist_vx(:))*weight

  END SUBROUTINE add_sums_to_results


  SUBROUTINE scale_results()

    USE constants, ONLY: pi, amu, rkb
    USE params, ONLY: r0, n0, vt0, dt, n_particles

    DOUBLE PRECISION :: F, W

    INTEGER :: ir,it,ip
    INTEGER :: ii

    F = n0*vt0/sqrt(2.0d0*pi)
    W = F*4*pi*r0**2*dt/N_particles
    !WRITE(*,*) F,W

    
    !
    ! use sums to compute n, T, v
    !
    DO ii = 1,3
       WHERE (res_n .gt. 0.0d0)
          res_v(:,:,:,ii) = res_v(:,:,:,ii)/DBLE(res_n(:,:,:))
          res_v2(:,:,:,ii) = res_v2(:,:,:,ii)/DBLE(res_n(:,:,:))
          res_t(:,:,:,ii) = (res_v2(:,:,:,ii) - res_v(:,:,:,ii)**2)*amu/rkb
       ELSEWHERE
          res_v(:,:,:,ii) = 0.0d0
          res_v2(:,:,:,ii) = 0.0d0
          res_t(:,:,:,ii) = 0.0d0
       ENDWHERE
    ENDDO
    res_t(:,:,:,4) = sum(res_t(:,:,:,1:3),dim=4)/3.0d0

    res_n(:,:,:) = res_n(:,:,:) / cell_volume(:,:,:) * W

    !write(*,'(1000ES10.3)') res_n(:,1,1)
    !write(*,'(1000ES10.3)') res_t(4,:,1,1)


    !
    ! column density
    !
    res_nxy(:,:) = res_nxy(:,:) * (W/delx/dely)


    !
    ! scale velocity histogram
    !
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             IF (SUM(res_hist_vs(ir,it,ip,:)) .gt. 0.0d0) THEN
                res_hist_vs(ir,it,ip,:) = res_hist_vs(ir,it,ip,:)/SUM(res_hist_vs(ir,it,ip,:))
             ENDIF
          ENDDO
       ENDDO
    ENDDO

    res_hist_vx(:) = res_hist_vx(:)/sum(res_hist_vx(:))


!!$    ! scale velocity histogram to be normalized
!!$    DO ir = 1,nr
!!$       DO it = 1,ntheta
!!$          DO ip = 1,nphi
!!$             DO ii = 1,3
!!$                res_hist_vi(ir,it,ip,ii,:) = res_hist_vi(ir,it,ip,ii,:) & 
!!$                     / (sum(res_hist_vi(ir,it,ip,ii,:))*delv)
!!$             ENDDO
!!$!             res_hist_v(:,:,:, ir,it,ip) = res_hist_v(:,:,:, ir,it,ip) &
!!$!                  / (sum(res_hist_v(:,:,:, ir,it,ip))*delv**3)
!!$          ENDDO
!!$       ENDDO
!!$    ENDDO

  END SUBROUTINE scale_results



  SUBROUTINE write_results()

    USE params, ONLY: r0, rt
    
    INTEGER :: ir, it, ip
    INTEGER :: ix,iy,iz
    INTEGER :: ii


!!$    !
!!$    OPEN(UNIT = 201, file = './data/results_params.txt')
!!$    WRITE(201,'(3I10)') nr, ntheta, nphi
!!$    WRITE(201,'(2ES15.7)') r0, rt
!!$    WRITE(201,'(3I10)') nx, ny, nz
!!$    WRITE(201,'(6ES15.7)') xmin, xmax, ymin, ymax, zmin, zmax
!!$    WRITE(201,'(I10)') nv
!!$    WRITE(201,'(ES15.7)') vmax 
!!$    CLOSE(201)


    !
    OPEN(UNIT=200, file = './data/results_cell_nut.txt')
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             !WRITE(200,'(11ES15.7)') res_n(ir, it, ip)
             WRITE(200,'(11ES15.7)') res_n(ir,it,ip), res_v(ir,it,ip,:), res_v2(ir,it,ip,:), &
                  res_t(ir,it,ip,:)
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=200)


    !
    OPEN(UNIT=210, file = './data/results_col_xy.txt')
    DO ix = 1,nx
       DO iy = 1,ny
          WRITE(210,'(ES15.7)') res_nxy(ix,iy)
       ENDDO
    ENDDO
    CLOSE(210)


    !
    OPEN(UNIT=220, file = './data/results_cell_hist_vs.txt') 
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             WRITE(220,'(1000ES15.7)') res_hist_vs(ir,it,ip,:)
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=220)
    

    !
    OPEN(UNIT=221, file = './data/results_hist_vx.txt') 
    WRITE(221,'(1000ES15.7)') res_hist_vx(:)
    CLOSE(UNIT=221)


!!$    !
!!$    OPEN(UNIT=203, file = './data/results_cell_hist_vi.txt') 
!!$    DO ir = 1,nr
!!$       DO it = 1,ntheta
!!$          DO ip = 1,nphi
!!$             DO ii = 1,3
!!$                WRITE(203,'(1000ES15.7)') res_hist_vi(ir,it,ip,ii,:)
!!$             ENDDO
!!$          ENDDO
!!$       ENDDO
!!$    ENDDO
!!$    CLOSE(UNIT=203)

  END SUBROUTINE write_results





  SUBROUTINE read_results()

    USE params, ONLY: r0, rt
    
    INTEGER :: ir, it, ip, ii

    INTEGER :: nr_p, ntheta_p, nphi_p, nv_p, nx_p, ny_p, nz_p
    DOUBLE PRECISION :: r0_p, rt_p
    DOUBLE PRECISION :: xmin_p, xmax_p, ymin_p, ymax_p, zmin_p, zmax_p, vmax_p

    LOGICAL :: OK

    !
    WRITE(*,*) "reading params"
    OPEN(UNIT = 201, file = './data/results_params.txt')
    READ(201,'(3I10)') nr_p, ntheta_p, nphi_p
    READ(201,'(2ES15.7)') r0_p, rt_p
    READ(201,'(3I10)') nx_p, ny_p, nz_p
    READ(201,'(6ES15.7)') xmin_p, xmax_p, ymin_p, ymax_p, zmin_p, zmax_p
    READ(201,'(I10)') nv_p
    READ(201,'(ES15.7)') vmax_p 
    CLOSE(201)

!!$    WRITE(*,*) nr_p, ntheta_p, nphi_p
!!$    WRITE(*,*) r0_p, rt_p
!!$    WRITE(*,*)  nx_p, ny_p, nz_p
!!$    WRITE(*,*) xmin_p, xmax_p, ymin_p, ymax_p, zmin_p, zmax_p
!!$    WRITE(*,*) nv_p
!!$    WRITE(*,*) vmax_p

    INQUIRE( FILE='./data/results_cell_nut.txt', EXIST=OK )
    !WRITE(*,*) OK
    IF (nr == nr_p .AND. ntheta == ntheta_p .AND. nphi == nphi_p .AND. OK) THEN

       !
       WRITE(*,*) "reading previous solution"
       OPEN(UNIT=202, file = './data/results_cell_nut.txt')
       DO ir = 1,nr
          DO it = 1,ntheta
             DO ip = 1,nphi
                READ(202,'(11ES15.7)') res_n(ir,it,ip), res_v(ir,it,ip,:), res_v2(ir,it,ip,:), &
                     res_t(ir,it,ip,:)
             ENDDO
          ENDDO
       ENDDO
       CLOSE(UNIT=202)

!!$    !
!!$    OPEN(UNIT=203, file = './data/results_cell_hist_vi.txt') 
!!$    DO ir = 1,nr
!!$       DO it = 1,ntheta
!!$          DO ip = 1,nphi
!!$             DO ii = 1,3
!!$                WRITE(203,'(1000ES15.7)') res_hist_vi(ir,it,ip,ii,:)
!!$             ENDDO
!!$          ENDDO
!!$       ENDDO
!!$    ENDDO
!!$    CLOSE(UNIT=203)

       INQUIRE( FILE='./data/results_cell_hist_vs.txt', EXIST=OK )
       !WRITE(*,*) OK
       IF (nv == nv_p .AND. OK) THEN
          !
          WRITE(*,*) "reading hist_vs"
          OPEN(UNIT=220, file = './data/results_cell_hist_vs.txt') 
          DO ir = 1,nr
             DO it = 1,ntheta
                DO ip = 1,nphi
                   READ(220,'(1000ES15.7)') res_hist_vs(ir,it,ip,:)
                ENDDO
             ENDDO
          ENDDO
          CLOSE(UNIT=220)
       ELSE
          WRITE(*,*) "stop due to nv or vmax"
          res_hist_vs(:,:,:,:) = 0.0d0
          !STOP
          !CALL MPI_Abort(MPI_COMM_WORLD, ierr)
       ENDIF

    ELSE
       WRITE(*,*) "stop due to nr or ..."
       res_n(:,:,:) = 0.0d0
       res_v(:,:,:,:) = 0.0d0
       res_v2(:,:,:,:) = 0.0d0
       res_t(:,:,:,:) = 0.0d0
       !STOP
       !CALL MPI_Abort(MPI_COMM_WORLD, ierr)
    ENDIF



    
    INQUIRE( FILE='./data/results_hist_vx.txt', EXIST=OK )
    !WRITE(*,*) OK
    IF (nv == nv_p .AND. OK) THEN
       !
       WRITE(*,*) "reading hist_vx"
       OPEN(UNIT=221, file = './data/results_hist_vx.txt') 
       READ(221,'(1000ES15.7)') res_hist_vx(:)
       CLOSE(UNIT=221)
    ELSE
       WRITE(*,*) "stop due to nv or vmax"
       res_hist_vx(:) = 0.0d0
       !STOP
       !CALL MPI_Abort(MPI_COMM_WORLD, ierr)
    ENDIF
    


!!$        IF (nx == nx_p .AND. ny == ny_p .AND. nz == nz_p .AND. &
!!$         xmin == xmin_p .AND. xmax == xmax_p .AND. &
!!$         ymin == ymin_p .AND. ymax == ymax_p .AND. &
!!$         zmin == zmin_p .AND. zmax == zmax_p) THEN
!!$        ENDIF

  END SUBROUTINE read_results

END MODULE domus
