MODULE domus

  USE params

  IMPLICIT NONE

  INTEGER, PARAMETER :: nx = 2, ny = 2, nz = 100
  INTEGER, PARAMETER :: nv = 40



  ! density, velocity, temperate by cell
  DOUBLE PRECISION :: delx, dely, delz

  INTEGER :: sums_n(nx,ny,nz)
  DOUBLE PRECISION :: sums_v(3,nx,ny,nz), sums_v2(3,nx,ny,nz)

  DOUBLE PRECISION :: res_n(nx,ny,nz)
  DOUBLE PRECISION :: res_v(3,nx,ny,nz), res_v2(3,nx,ny,nz)
  DOUBLE PRECISION :: res_t(4,nx,ny,nz)


  ! velocity histograms by cell
  DOUBLE PRECISION :: delv, vmax

  INTEGER :: sums_hist_vi(nv, 3, nx, ny, nz)
  !INTEGER :: sums_hist_v(nv, nv, nv, nx, ny, nz)

  DOUBLE PRECISION :: res_hist_vi(nv, 3, nx, ny, nz)
  !DOUBLE PRECISION :: res_hist_v(nv, nv, nv, nx, ny, nz)


  
CONTAINS

  SUBROUTINE init_domus()


    CALL zero_sums()
    CALL zero_results()


    delx = (xmax-xmin)/nx
    dely = (ymax-ymin)/ny 
    delz = (zmax-zmin)/nz

    delv = 0.5d0*vt0
    vmax = delv*(nv/2.0d0)


    write(*,*) " vt*dt/dx = ", vt0*dt/(delx)
    write(*,*) " vt*dt/dy = ", vt0*dt/(dely)
    write(*,*) " vt*dt/dz = ", vt0*dt/(delz)

  END SUBROUTINE init_domus


  SUBROUTINE zero_sums()
    
    sums_n(:,:,:) = 0
    sums_v(:,:,:,:) = 0
    sums_v2(:,:,:,:) = 0

  END SUBROUTINE zero_sums


  SUBROUTINE zero_results()
    
    res_n(:,:,:) = 0.0d0
    res_v(:,:,:,:) = 0.0d0
    res_v2(:,:,:,:) = 0.0d0

  END SUBROUTINE zero_results





  SUBROUTINE increment_sums(x,v)

    DOUBLE PRECISION, INTENT(IN) :: x(3), v(3)

    INTEGER :: indx, indy, indz, indv(3)
    INTEGER :: ii

    indx = ceiling((x(1)-xmin)/delx)
    indy = ceiling((x(2)-ymin)/dely)
    indz = ceiling((x(3)-zmin)/delz)

    sums_n(indx,indy,indz) = sums_n(indx,indy,indz) + 1
    sums_v(:,indx,indy,indz) = sums_v(:,indx,indy,indz) + v
    sums_v2(:,indx,indy,indz) = sums_v2(:,indx,indy,indz) + v**2


    IF (ALL(abs(v(:)) .le. vmax)) THEN
       FORALL(ii=1:3) indv(ii) = ceiling((v(ii)+vmax)/delv)
       FORALL(ii=1:3) sums_hist_vi(indv(ii),ii, indx,indy,indz) = &
            sums_hist_vi(indv(ii),ii, indx,indy,indz) + 1
!       sums_hist_v(indv(1),indv(2),indv(3), indx,indy,indz) = &
!            sums_hist_v(indv(1),indv(2),indv(3), indx,indy,indz) + 1
    ENDIF

  END SUBROUTINE increment_sums




  SUBROUTINE add_sums_to_results(weight)

    DOUBLE PRECISION, INTENT(IN) :: weight

    res_n(:,:,:) = res_n(:,:,:) + DBLE(sums_n(:,:,:))*weight
    res_v(:,:,:,:)  = res_v(:,:,:,:)  + sums_v(:,:,:,:)*weight
    res_v2(:,:,:,:) = res_v2(:,:,:,:) + sums_v2(:,:,:,:)*weight

    res_hist_vi(:,:, :,:,:)  = res_hist_vi(:,:, :,:,:)  + DBLE(sums_hist_vi(:,:, :,:,:))*weight
!    res_hist_v(:,:,:, :,:,:) = res_hist_v(:,:,:, :,:,:) + DBLE(sums_hist_v(:,:,:, :,:,:))*weight

  END SUBROUTINE add_sums_to_results


  SUBROUTINE scale_results()

    INTEGER :: ix, iy, iz, ii, i

    F = n0*vt0/sqrt(2.0d0*pi)
    W = F*(xmax-xmin)*(ymax-ymin)*dt/N_particles

    WRITE(*,*) F,W


    ! use sums to compute n, T, v
    DO ii = 1,3
       res_v(ii,:,:,:) = res_v(ii,:,:,:)/DBLE(res_n(:,:,:))
       res_v2(ii,:,:,:) = res_v2(ii,:,:,:)/DBLE(res_n(:,:,:))
       res_t(ii,:,:,:) = (res_v2(ii,:,:,:) - res_v(ii,:,:,:)**2)*amu/rkb
    ENDDO
    res_t(4,:,:,:) = sum(res_t(:,:,:,:),dim=1)/3.0d0

    res_n(:,:,:) = res_n(:,:,:) * (W/(delx*dely*delz))

    write(*,'(1000ES10.3)') res_n(1,1,:)
    write(*,'(1000ES10.3)') res_t(2,1,1,:)

    ! scale velocity histogram to be normalized
    DO ix = 1,nx
       DO iy = 1,ny
          DO iz = 1,nz
             DO ii = 1,3
                res_hist_vi(:,ii, ix,iy,iz) = res_hist_vi(:,ii, ix,iy,iz) & 
                     / (sum(res_hist_vi(:,ii, ix,iy,iz))*delv)
             ENDDO
!             res_hist_v(:,:,:, ix,iy,iz) = res_hist_v(:,:,:, ix,iy,iz) &
!                  / (sum(res_hist_v(:,:,:, ix,iy,iz))*delv**3)
          ENDDO
       ENDDO
    ENDDO

  END SUBROUTINE scale_results



  SUBROUTINE write_results()
    
    INTEGER :: ix, iy, iz, ii


    OPEN(UNIT = 201, file = './data/results_params.txt')
    WRITE(201,'(3I10)') nx, ny, nz
    WRITE(201,'(2ES15.7)') xmin, xmax
    WRITE(201,'(2ES15.7)') ymin, ymax
    WRITE(201,'(2ES15.7)') zmin, zmax
    WRITE(201,'(I10)') nv
    WRITE(201,'(ES15.7)') vmax 
    CLOSE(201)


    OPEN(UNIT=202, file = './data/results_cell_nut.txt')
    DO ix = 1,nx
       DO iy = 1,ny
          DO iz = 1,nz
             !WRITE(202,'(11ES15.7)') res_n(ix,iy,iz)
             WRITE(202,'(11ES15.7)') res_n(ix,iy,iz), res_v(:,ix,iy,iz), res_v2(:,ix,iy,iz), &
                  res_t(:,ix,iy,iz)
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=202)


    OPEN(UNIT=203, file = './data/results_cell_hist_vi.txt') 
    DO ix = 1,nx
       DO iy = 1,ny
          DO iz = 1,nz
             DO ii = 1,3
                WRITE(203,'(1000ES15.7)') res_hist_vi(:,ii,ix,iy,iz)
             ENDDO
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=203)





   

  END SUBROUTINE write_results

END MODULE domus
