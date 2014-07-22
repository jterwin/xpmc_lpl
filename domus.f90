MODULE domus

  USE params

  IMPLICIT NONE

  ! cell grid properties
  INTEGER, PARAMETER :: nr = 400, ntheta = 19, nphi = 36
  INTEGER, PARAMETER :: nv = 40

  DOUBLE PRECISION :: cell_rb(0:nr)
  DOUBLE PRECISION :: cell_volume(nr,ntheta,nphi)

  DOUBLE PRECISION :: delr, deltheta, delphi


  ! density, velocity, temperate by cell
  INTEGER :: sums_n(nr,ntheta,nphi)
  DOUBLE PRECISION :: sums_v(nr,ntheta,nphi,3), sums_v2(nr,ntheta,nphi,3)

  DOUBLE PRECISION :: res_n(nr,ntheta,nphi)
  DOUBLE PRECISION :: res_v(nr,ntheta,nphi,3), res_v2(nr,ntheta,nphi,3)
  DOUBLE PRECISION :: res_t(nr,ntheta,nphi,4)


  ! velocity histograms by cell
  DOUBLE PRECISION :: delv, vmax

  INTEGER :: sums_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !INTEGER :: sums_hist_v(nv, nv, nv, nr,ntheta,nphi)

  DOUBLE PRECISION :: res_hist_vi(nr,ntheta,nphi,3,nv)
!!$  !DOUBLE PRECISION :: res_hist_v(nv, nv, nr,ntheta,nphi)





  
CONTAINS

  SUBROUTINE init_domus()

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


    delv = 0.5d0*vt0
    vmax = delv*(nv/2.0d0)


  END SUBROUTINE init_domus


  SUBROUTINE zero_sums()
    
    sums_n(:,:,:) = 0
    sums_v(:,:,:,:) = 0
    sums_v2(:,:,:,:) = 0

    sums_hist_vi(:,:,:,:,:) = 0

  END SUBROUTINE zero_sums


  SUBROUTINE zero_results()
    
    res_n(:,:,:) = 0.0d0
    res_v(:,:,:,:) = 0.0d0
    res_v2(:,:,:,:) = 0.0d0

    res_hist_vi(:,:,:,:,:) = 0.0d0

  END SUBROUTINE zero_results





  SUBROUTINE increment_sums(x,v)

    USE subs, ONLY: Vxyz_to_Vrtp

    DOUBLE PRECISION, INTENT(IN) :: x(3), v(3)

    INTEGER :: indr, indt, indp
    DOUBLE PRECISION :: r, theta, phi

    INTEGER :: ii,indv(3)
    DOUBLE PRECISION :: vtemp(3)

    ! get cell index
    r = sqrt(sum(x(:)**2))
    theta = acos(x(3)/r)
    phi = atan2(x(2),x(1))

    indr = ceiling((r-r0)/delr)
    indt = ceiling(theta/deltheta)
    indp = ceiling((phi+pi)/delphi)

    vtemp = Vxyz_to_Vrtp(v,x)

    ! update sums
    sums_n(indr,indt,indp)     = sums_n(indr,indt,indp) + 1
    sums_v(indr,indt,indp,:)  = sums_v(indr,indt,indp,:) + vtemp
    sums_v2(indr,indt,indp,:) = sums_v2(indr,indt,indp,:) + vtemp**2


    IF (ALL(abs(vtemp(:)) .le. vmax)) THEN
       FORALL(ii=1:3) indv(ii) = ceiling((vtemp(ii)+vmax)/delv)
       FORALL(ii=1:3) sums_hist_vi(indr,indt,indp, ii,indv(ii)) = &
            sums_hist_vi(indr,indt,indp, ii,indv(ii)) + 1
       !sums_hist_v(indv(1),indv(2),indv(3), indr,indt,indp) = &
       !     sums_hist_v(indv(1),indv(2),indv(3), indr,indt,indp) + 1
    ENDIF

  END SUBROUTINE increment_sums




  SUBROUTINE add_sums_to_results(weight)

    DOUBLE PRECISION, INTENT(IN) :: weight

    res_n(:,:,:) = res_n(:,:,:) + DBLE(sums_n(:,:,:))*weight
    res_v(:,:,:,:)  = res_v(:,:,:,:)  + sums_v(:,:,:,:)*weight
    res_v2(:,:,:,:) = res_v2(:,:,:,:) + sums_v2(:,:,:,:)*weight

    res_hist_vi(:,:, :,:,:)  = res_hist_vi(:,:, :,:,:)  + DBLE(sums_hist_vi(:,:, :,:,:))*weight
    !res_hist_v(:,:,:, :,:,:) = res_hist_v(:,:,:, :,:,:) + DBLE(sums_hist_v(:,:,:, :,:,:))*weight

  END SUBROUTINE add_sums_to_results


  SUBROUTINE scale_results()

    INTEGER :: ir,it,ip,ii

    F = n0*vt0/sqrt(2.0d0*pi)
    W = F*4*pi*r0**2*dt/N_particles

    WRITE(*,*) F,W


    ! use sums to compute n, T, v
    DO ii = 1,3
       res_v(:,:,:,ii) = res_v(:,:,:,ii)/DBLE(res_n(:,:,:))
       res_v2(:,:,:,ii) = res_v2(:,:,:,ii)/DBLE(res_n(:,:,:))
       res_t(:,:,:,ii) = (res_v2(:,:,:,ii) - res_v(:,:,:,ii)**2)*amu/rkb
    ENDDO
    res_t(:,:,:,4) = sum(res_t(:,:,:,:),dim=4)/3.0d0

    res_n(:,:,:) = res_n(:,:,:) / cell_volume(:,:,:) * W

    !write(*,'(1000ES10.3)') res_n(:,1,1)
    !write(*,'(1000ES10.3)') res_t(4,:,1,1)

    ! scale velocity histogram to be normalized
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             DO ii = 1,3
                res_hist_vi(ir,it,ip,ii,:) = res_hist_vi(ir,it,ip,ii,:) & 
                     / (sum(res_hist_vi(ir,it,ip,ii,:))*delv)
             ENDDO
!             res_hist_v(:,:,:, ir,it,ip) = res_hist_v(:,:,:, ir,it,ip) &
!                  / (sum(res_hist_v(:,:,:, ir,it,ip))*delv**3)
          ENDDO
       ENDDO
    ENDDO

  END SUBROUTINE scale_results



  SUBROUTINE write_results()
    
    INTEGER :: ir, it, ip, ii


    !
    OPEN(UNIT = 201, file = './data/results_params.txt')
    WRITE(201,'(3I10)') nr, ntheta, nphi
    WRITE(201,'(2ES15.7)') r0, rt
    WRITE(201,'(I10)') nv
    WRITE(201,'(ES15.7)') vmax 
    CLOSE(201)


    !
    OPEN(UNIT=202, file = './data/results_cell_nut.txt')
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             !WRITE(202,'(11ES15.7)') res_n(ir, it, ip)
             WRITE(202,'(11ES15.7)') res_n(ir,it,ip), res_v(ir,it,ip,:), res_v2(ir,it,ip,:), &
                  res_t(ir,it,ip,:)
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=202)


    !
    OPEN(UNIT=203, file = './data/results_cell_hist_vi.txt') 
    DO ir = 1,nr
       DO it = 1,ntheta
          DO ip = 1,nphi
             DO ii = 1,3
                WRITE(203,'(1000ES15.7)') res_hist_vi(ir,it,ip,ii,:)
             ENDDO
          ENDDO
       ENDDO
    ENDDO
    CLOSE(UNIT=203)


  END SUBROUTINE write_results



!!$  FUNCTION Vxyz_to_Vrtp(v, x)
!!$
!!$    DOUBLE PRECISION :: Vxyz_to_Vrtp(3)
!!$    DOUBLE PRECISION, INTENT(IN) :: v(3), x(3)
!!$
!!$    DOUBLE PRECISION :: r, rho
!!$
!!$    r = sqrt(sum(x(:)**2))
!!$    rho = sqrt(sum(x(1:2)**2))
!!$    
!!$    Vxyz_to_Vrtp(1) = (x(1)*v(1)+x(2)*v(2)+x(3)*v(3))/r
!!$    Vxyz_to_Vrtp(2) = (x(3)*(x(1)*v(1)+x(2)*v(2))-rho**2*v(3))/(r*rho)
!!$    Vxyz_to_Vrtp(3) = (-x(2)*v(1)+x(1)*v(2))/rho
!!$    
!!$  END FUNCTION Vxyz_to_Vrtp

END MODULE domus
