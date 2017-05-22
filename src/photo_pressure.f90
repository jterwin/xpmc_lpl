!>  \brief compute the radiation pressure due to scattering of Lyman-alpha
!>
!>  Given a stellar photon flux per area per velocity \f$ F_v(v) \f$,
!>  the absorption rate at some velocity is
!>  \f[ g_v(r) = \int \sigma_{v0} \phi_v(v^\prime-v) F_v(r,v^\prime) \exp -\tau_v(r,v^\prime) dv^\prime \f]
!>  where \f$ \sigma_{v0} \f$ is the absorption strength, 
!>  \f$ \phi_v \f$ is a Lorentzian profile with parameter \f$ \gamma_v \f$,
!>  and \f$ \tau_v(v) \f$ is the optical depth
!>  along the line of sight to the star.
!>
!>  The force of the radiation pressure is then computed as \f$ g_v \frac{h}{\lambda_0} \f$.
!>
!>  \f[ \sigma_{v0} = \frac{e^2 \lambda_0}{4 \pi \epsilon_0 m_e c} f_0 \f]
!>  \f[ \gamma_v = \frac{A_0}{4 \pi} \lambda_0 \f]
!>  \f[ \tau_v(r) = \int_0^r \int_{-\infty}^\infty \sigma_{v0} \phi_v(v^\prime-v) n_v(r^\prime, v^\prime) dv^\prime dr^\prime \f]
module photo_pressure

  use constants, only: dp
  use regnum, only: stsec_nr, stsec_ntheta, stsec_nphi, stsec_nv

  implicit none


  real(dp) :: phpres_sigma(stsec_nv, stsec_nr, stsec_ntheta, stsec_nphi)   !< broadened absorption cross section
  real(dp) :: phpres_tau(stsec_nv, stsec_nr, stsec_ntheta, stsec_nphi)     !< optical depth from star
  real(dp) :: phpres_flux(stsec_nv, stsec_nr, stsec_ntheta, stsec_nphi)    !< photon flux
  real(dp) :: phpres_ga(stsec_nv, stsec_nr, stsec_ntheta, stsec_nphi)      !< absorption rate
  real(dp) :: phpres_beta(stsec_nv, stsec_nr, stsec_ntheta, stsec_nphi)    !< ratio of radiation pressure to stellar gravity

  real(dp) :: phpres_beta_thin(stsec_nv)                                   !< beta in optical thin limit (tau=0) at 1 AU

contains


  function photo_pressure_beta(xs, vs, rs) result(beta)
    
    !use constants, only: AU
    use params, only: R_orbit, R_planet
    use regnum, only: locate_stsec_index, stsec_vmin, stsec_delv, stsec_rmin

    real(dp), intent(in) :: xs(3)   !< particle position relative to star
    real(dp), intent(in) :: vs(3)   !< particle velocity relative to star
    real(dp), intent(in) :: rs      !< distance from star
    real(dp) :: beta

    real(dp) :: vr, vc_i, beta_i, beta_ip1, rho
    integer :: indv, indr, indt, indp


    !
    ! find indv interval, handle extremes
    !
    vr = sum(xs*vs)/rs
    indv = floor((vr-stsec_vmin)/stsec_delv+0.5_dp)
    if (indv < 1) indv = 1
    if (indv > stsec_nv-1) indv = stsec_nv-1
    vc_i = stsec_vmin + (real(indv,dp) - 0.5_dp)*stsec_delv
    

    !
    ! find determine whether to use thin limit, grid value, or shadow
    !
    call locate_stsec_index(xs, rs, indr, indt, indp)
    
    if ( (indt < 0) .or. (indp < 0) .or. (rs < stsec_rmin) ) then
       ! thin limit
       beta_i = phpres_beta_thin(indv)
       beta_ip1 = phpres_beta_thin(indv+1)
       
    else

       rho = sqrt(xs(2)**2+xs(3)**2)
       if ( (rs >= R_orbit) .and. (rho <= (R_planet/R_orbit)*rs) ) then
          ! in shadow
          beta_i = 0.0_dp
          beta_ip1 = 0.0_dp
       elseif (indr > 0) then
          ! inside stsec grid
          beta_i = phpres_beta(indv,indr,indt,indp)
          beta_ip1 = phpres_beta(indv+1,indr,indt,indp)
       else
          ! use indr=stsec_nr, assume thin beyond that
          beta_i = phpres_beta(indv,stsec_nr,indt,indp)
          beta_ip1 = phpres_beta(indv+1,stsec_nr,indt,indp)
       endif
    endif

    !
    ! linear interpolate and handle extremes
    !
    beta = beta_i + (beta_ip1-beta_i)*(vr-vc_i)/stsec_delv
    if (beta < 0.0_dp) beta = 0.0_dp
    !beta = 0.0_dp
    
    return

  end function photo_pressure_beta
  
  !
  !>  \brief updates the force arrays
  !
  !>  \todo
  !>   - fill in
  !
  subroutine update_photo_pressure()

    use constants, only: AU, parsec, c_0, hplnk, m_H, pi, Gcnst
    use params, only: F_lya, lambda0, sigma_v0, gamma_v, vt0, R0, R_orbit, R_planet, M_star
    use regnum, only: stsec_rmin, stsec_delr, stsec_thetamin, stsec_deltheta, &
         stsec_phimin, stsec_delphi, stsec_vmin, stsec_delv, stsec_n, stsec_nvx
    use ExtFiles, only: UVstruct, ReadUV_wood

    type(UVstruct) :: solarvals

    real(dp) :: v(0:stsec_nv), vc(stsec_nv)
    real(dp) :: lambda(0:stsec_nv)

    real(dp) :: phi_v(stsec_nv), phi_v0(stsec_nv)
    real(dp) :: lcdf_mat(stsec_nv, stsec_nv)
    
    integer :: iv, ir, it, ip, iv2
    real(dp) :: rc

    real(dp) :: geom_ext(stsec_nr,stsec_ntheta,stsec_nphi)
    integer :: MMR1, MMR2, MMT1, MMT2, MMP1, MMP2
    integer :: mr, mt, mp
    real(dp) :: rmin, tmin, pmin, rsc, thetac, phic, xc, yc, zc
    integer :: acount
    integer, parameter :: nbref = 10

    
    write(*,*) ""
    write(*,'(A,F5.2,A)') "updating photo_pressure: (F_lya = ", F_lya, ")"

    
    !
    ! compute lambda, flux, and phi_v0
    !
    v(0) = stsec_vmin
    do iv = 1, stsec_nv
       v(iv) = stsec_vmin + real(iv,dp)*stsec_delv
       vc(iv) = stsec_vmin + (real(iv)-0.5_dp)*stsec_delv
    end do
    lambda(:) = lambda0 * (1.0_dp + v(:)/c_0)
    
    !call ReadUV_bins(lambda, solarvals)
    !solarvals%flux(:) = solarvals%flux(:) / stsec_delv

    ! NOTE: to convert units:
    !          * (47.1 parsec/ 1 AU)**2   scale to distance
    !          / (hc/lambda)              convert J to photons
    !          * lambda/c                 convert m^-1 to (m s^-1)^-1
    call ReadUV_wood(lambda, solarvals)
    !solarvals%flux(:) = solarvals%flux(:) / ( (1.03e-7_dp)**2 * 1.63e-18 )    ! convert J to photons, and scale 47 Parsec to 1AU
    solarvals%flux(:) = F_lya * solarvals%flux(:) * (47.1*parsec/AU)**2 / (hplnk*c_0/lambda0) * (lambda0/c_0)
    
    !
    phi_v0(:) = (1.0_dp/vt0/sqrt(2.0_dp*pi)) * exp(-0.5_dp*(vc(:)/vt0)**2)
    
!!$    do iv = 1, solarvals%nlam
!!$       write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(iv)/1e-9, solarvals%flux(iv), sigma_v0*phi_v0(iv)
!!$    end do

    do iv = 1, stsec_nv
       do iv2 = 1, stsec_nv
          lcdf_mat(iv, iv2) = (atan((v(iv2)-vc(iv))/gamma_v) - atan((v(iv2-1)-vc(iv))/gamma_v))/pi
       end do
    end do
    

    !
    ! compute geom_ext (extinction due to planet
    !
    MMR1 = floor((R_orbit-R0-stsec_rmin)/stsec_delr)
    MMR2 = floor((R_orbit-stsec_rmin)/stsec_delr)
    MMT1 = floor((pi/2.0_dp-R0/R_orbit-stsec_thetamin)/stsec_deltheta)
    MMT2 = floor((pi/2.0_dp+R0/R_orbit-stsec_thetamin)/stsec_deltheta)
    MMP1 = floor((-R0/R_orbit-stsec_phimin)/stsec_delphi)
    MMP2 = floor(( R0/R_orbit-stsec_phimin)/stsec_delphi)

    geom_ext(:,:,:) = 1.0_dp
    
    do mp = MMP1, MMP2
       do mt = MMT1, MMT2
          do mr = MMR1, MMR2
             rmin = stsec_rmin + real(mr-1,dp)*stsec_delr
             tmin = stsec_thetamin + real(mt-1,dp)*stsec_deltheta
             pmin = stsec_phimin   + real(mp-1,dp)*stsec_delphi
             acount = 0
             do it = 1, nbref
                do ip = 1, nbref
                   rsc    = min(rmin + stsec_delr/real(nbref,dp), R_orbit)
                   thetac = tmin + (real(it,dp)-0.5)*stsec_deltheta/real(nbref,dp)
                   phic   = pmin + (real(ip,dp)-0.5)*stsec_delphi/real(nbref,dp)
                   xc = rsc*sin(thetac)*cos(phic) - R_orbit
                   yc = rsc*sin(thetac)*sin(phic)
                   zc = rsc*cos(thetac)
                   if (xc**2+yc**2+zc**2 > R_planet**2) then
                      acount = acount + 1
                   end if
                end do
             end do
             geom_ext(mr,mt,mp) = real(acount)/nbref**2
          end do
       end do
    end do

    do mr = MMR2+1, stsec_nr
       geom_ext(mr,:,:) = geom_ext(MMR2,:,:)
    end do
    

    !
    ! compute flux, ga, tau, sigma
    !
    do ip = 1, stsec_nphi
       do it = 1, stsec_ntheta

          ir = 1
          rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
          
          if (stsec_n(ir,it,ip) > 0.0_dp) then
             phi_v = stsec_nvx(:,ir,it,ip) / stsec_n(ir,it,ip)
          else
             phi_v = phi_v0
          end if
          phpres_sigma(:,ir,it,ip) = sigma_v0 * matmul(lcdf_mat, phi_v)
          !phpres_sigma(:,ir,it,ip) = sigma_v0 * phi_v
          
          phpres_tau(:,ir,it,ip) = 0.5_dp * phpres_sigma(:,ir,it,ip) * stsec_n(ir,it,ip) * stsec_delr
          phpres_flux(:,ir,it,ip) = solarvals%flux(:) * exp(-phpres_tau(:,ir,it,ip)) * (AU/rc)**2
          phpres_ga(:,ir,it,ip) = sigma_v0*phpres_flux(:,ir,it,ip)

          do ir = 2, stsec_nr

             ! update sigma
             if (stsec_n(ir,it,ip) > 0.0_dp) then
                phi_v = stsec_nvx(:,ir,it,ip) / stsec_n(ir,it,ip)
             else
                phi_v = phi_v0
             end if
             phpres_sigma(:,ir,it,ip) = sigma_v0 * matmul(lcdf_mat, phi_v)
             !phpres_sigma(:,ir,it,ip) = sigma_v0 * phi_v

             ! update tau, flux, and ga
             if (geom_ext(ir,it,ip) > 0.0_dp) then

                rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr

                phpres_tau(:,ir,it,ip) = phpres_tau(:,ir-1,it,ip) &
                     + 0.5_dp * (phpres_sigma(:,ir-1,it,ip)*stsec_n(ir-1,it,ip) &
                     + phpres_sigma(:,ir,it,ip)*stsec_n(ir,it,ip) ) * stsec_delr
                phpres_flux(:,ir,it,ip) = solarvals%flux(:) * exp(-phpres_tau(:,ir,it,ip)) * (AU/rc)**2
                phpres_ga(:,ir,it,ip) = sigma_v0*phpres_flux(:,ir,it,ip)
          
             else

                phpres_tau(:,ir,it,ip) = 1.0e50_dp
                phpres_flux(:,ir,it,ip) = 0.0_dp
                phpres_ga(:,ir,it,ip) = 0.0_dp
                
             end if

          end do
       end do
    end do
    

    do ir = 1, stsec_nr
       rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
       phpres_beta(:,ir,:,:) = phpres_ga(:,ir,:,:) * (hplnk/lambda0/(Gcnst*M_star*m_H/rc**2))
    end do


    phpres_beta_thin(:) = sigma_v0 * solarvals%flux(:) * (hplnk/lambda0/(Gcnst*M_star*m_H/AU**2))
    
  end subroutine update_photo_pressure



  
  !
  !>  \brief writes ionization arrays to file
  !
  subroutine write_photo_pressure(filename, groupname)

    character(len=*), intent(in) :: filename   !< the filename    
    character(len=*), intent(in) :: groupname  !< optional subgroup within hdf file

    integer :: len

    len = len_trim(filename)

    if (filename((len-2):len) == ".h5") then

       call write_photo_pressure_hdf(filename, groupname)

    else if (filename((len-3):len) == ".txt") then
       call write_photo_pressure_txt(filename)
    end if

  end subroutine write_photo_pressure


  !
  !>  \brief writes ionization arrays to text file
  !
  !>  columns are t_ion_cell, flux_avg, col_avg
  !
  subroutine write_photo_pressure_txt(filename)

    character(len=*), intent(in) :: filename   !< the filename 

    character(len=128) :: filename_ion
!!$    integer :: ir, it, ip

    !
    filename_ion = filename(1:len_trim(filename)) // "_photoion.txt"
    write(*,*) "writing photo_pressure to text file: " // trim(filename_ion)

!!$    !
!!$    open(unit=300, file = filename_ion)
!!$    do ir = 1, stsec_nr
!!$       do it = 1, stsec_ntheta
!!$          do ip = 1, stsec_nphi
!!$             write(300,'(11ES15.7)') t_ion_cell(ir,it,ip), flux_avg(ir,it,ip), col_avg(ir,it,ip)
!!$          enddo
!!$       enddo
!!$    enddo
!!$    close(UNIT=300)

  end subroutine write_photo_pressure_txt


  !
  !>  \brief write ionization to hdf5 file
  !
  subroutine write_photo_pressure_hdf(filename, groupname)

    use hdf5_utils

    character(len=*), intent(in) :: filename    !< the hdf filename    
    character(len=*), intent(in) :: groupname   !< subgroup within hdf file

    integer(HID_T) :: file_id, loc_id, group_id

    ! 
    if (len_trim(groupname) > 0) then
       write(*,*) "writing photo_pressure to hdf file " // trim(filename) // "/" // trim(groupname)
    else
       write(*,*) "writing photo_pressure to hdf file " // trim(filename)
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

    !
    call hdf_create_group(loc_id, "photo_pres")

    !
    call hdf_write_dataset(loc_id, "photo_pres/sigma", phpres_sigma)
    call hdf_write_dataset(loc_id, "photo_pres/tau", phpres_tau)
    call hdf_write_dataset(loc_id, "photo_pres/flux", phpres_flux)
    call hdf_write_dataset(loc_id, "photo_pres/ga", phpres_ga)
    call hdf_write_dataset(loc_id, "photo_pres/beta", phpres_beta)

    call hdf_write_dataset(loc_id, "photo_pres/beta_thin", phpres_beta_thin)

!!$    !
!!$    call hdf_write_dataset(loc_id, "photo_pres/t_ion_thin", t_ion_thin)
!!$    call hdf_write_dataset(loc_id, "photo_pres/dp_ion_thin", dP_ion_thin)
    
    
    if (len_trim(groupname) > 0) then
       call hdf_close_group(group_id)
    end if

    ! close file
    call hdf_close_file(file_id)
  
  end subroutine write_photo_pressure_hdf

  
end module photo_pressure
