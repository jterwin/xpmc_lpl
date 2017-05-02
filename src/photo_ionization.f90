!
!> \brief module to handle photo-ionization
!
module photo_ionization

  use constants, only: dp
  use regnum, ONLY: stsec_nr, stsec_ntheta, stsec_nphi
  implicit none

  !
  real(dp) :: phion_flux(stsec_nr,stsec_ntheta,stsec_nphi)     !< average solar energy flux in each cell
  real(dp) :: phion_coln(stsec_nr,stsec_ntheta,stsec_nphi)     !< average column density in each cell
  real(dp) :: phion_t_ion(stsec_nr,stsec_ntheta,stsec_nphi)    !< average ionization lifetime
  real(dp) :: phion_dP_ion(stsec_nr,stsec_ntheta,stsec_nphi)   !< probabilty of ionization for a time step

  !
  real(dp) :: phion_t_ion_thin    !< ionization lifetime at 1 AU without shielding
  real(dp) :: phion_dP_ion_thin   !< probability of ionization for each time-step at 1AU

contains


  !
  !> \brief return logical true/false if particle is ionized this time step
  !
  function is_ionized(xs, rs)

    use constants, only: AU
    use params, only: R_planet, R_orbit, dt
    use regnum, only: locate_stsec_index, stsec_rmin, stsec_rmax

    logical :: is_ionized
    real(dp), intent(in) :: xs(3)   !< particle position relative to star
    real(dp), intent(in) :: rs      !< distance from star

    integer :: indr, indt, indp

    real(dp) :: rho, t_ion, dp_ion, ran


    !
    ! compute dp_ion
    !
    call locate_stsec_index(xs, rs, indr, indt, indp)

    if ( (indt < 0) .or. (indp < 0) .or. (rs < stsec_rmin) ) then
       ! thin limit
       t_ion = phion_t_ion_thin * (rs/AU)**2
       dp_ion = 1-exp(-dt/t_ion)
    else

       rho = sqrt(xs(2)**2+xs(3)**2)
       if ( (rs >= R_orbit) .and. (rho <= (R_planet/R_orbit)*rs) ) then
          ! in shadow
          dp_ion = 0.0_dp
          !write(*,*) "here"
       elseif (indr > 0) then
          ! inside stec
          t_ion = phion_t_ion(indr,indt,indp)
          dp_ion = phion_dP_ion(indr,indt,indp)
       else
          ! need to include coln
          t_ion = 1.0_dp/( phion_flux(stsec_nr,indt,indp) * (rs/stsec_rmax)**2 )
          dp_ion = 1.0_dp - exp(-dt/t_ion)
          !write(*,*) rs/AU, dp
       endif
    endif


    !
    ! determine is_ionized
    !
    call random_number(ran)

    if (ran <= dp_ion) then
       is_ionized = .true.
    else
       is_ionized = .false.
    endif

    return

  end function is_ionized


  !>  \brief updates ionization rates based on new corona profile
  !>
  !>  Assuming regnum::plrtp_n has been updated, the following are update
  !>   - ::phion_flux
  !>   - ::phion_coln
  !>   - ::phion_t_ion
  !>   - ::phion_dp_ion
  !>   - ::phion_t_ion_thin
  !>   - ::phion_dp_ion_thin
  !>
  !>  \todo
  !>   - check for IEEE_INVALID_FLAG IEEE_DIVIDE_BY_ZERO
  subroutine update_photo_ionization()

    use constants, ONLY: AU, c_0, pi, hplnk, eV, E0
    use params, ONLY: r_planet, r0, r_orbit, F_ion, dt
    use regnum, ONLY: locate_stsec_index, stsec_n, stsec_rmin, stsec_thetamin, stsec_phimin, &
         stsec_delr, stsec_deltheta, stsec_delphi

    use ExtFiles, only: UVstruct, ReadUV_bins
    use subs, only: interp, gauleg

    integer :: ir, it, ip, il
    !real(dp) :: stsec_rb(0:stsec_nr), stsec_volume(stsec_nr,stsec_ntheta,stsec_nphi)
    real(dp) :: geom_ext(stsec_nr,stsec_ntheta,stsec_nphi)
    
    integer, parameter :: nLam = 92
    type(uvstruct) :: solarvals
    real(dp) :: lambda(0:nLam), lam_gl(4), w_gl(4)

    
    integer :: MMR1, MMR2, MMT1, MMT2, MMP1, MMP2
    integer :: mr, mt, mp
    real(dp) :: rmin, tmin, pmin, rsc, thetac, phic, xc, yc, zc, rc
    integer :: acount
    integer, parameter :: nbref = 10

    
    !
    write(*,*) ""
    write(*,*) "updating photo_ionization"

    
    !
    ! compute lambda, flux, and sigma
    !
    lambda(0) = 0.5e-9_dp
    do il = 1, nLam-1
       lambda(il) = real(il,dp)*1e-9
    enddo
    lambda(92) = hplnk*c_0/(E0*ev)  ! 91.16 nm
    call ReadUV_bins(lambda, solarvals)

    !stop "testing" 

    do il = 1, nLam
       !solarvals%sigma(il) = h2_xsec(c_0/solarvals%lam(il))
       call gauleg(lambda(il-1), lambda(il), lam_gl, w_gl)
       solarvals%sigma(il) = sum(h2_xsec(c_0/lam_gl)*w_gl)/(lambda(il)-lambda(il-1))
    end do
!!$    do il = 1, solarvals%nlam
!!$       write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(il)/1e-9, solarvals%flux(il), solarvals%sigma(il)
!!$    end do

    !stop "testing" 


    !
    ! update thin limits
    !
    phion_t_ion_thin = 1.0_dp / (F_ion*sum(solarvals%flux*solarvals%sigma))
    phion_dP_ion_thin = 1.0_dp - exp(-dt/phion_t_ion_thin)

    write(*,*) ""
    write(*,'(A40,ES12.4)') "average ionization cross section", sum(solarvals%flux*solarvals%sigma)/sum(solarvals%flux)
    write(*,'(A40,ES12.4)') "avearage photon flux", sum(solarvals%flux)*(AU/r_orbit)**2
    write(*,'(A40,ES12.4)') "t_ion_thin (at 1 Au)", phion_t_ion_thin
    write(*,'(A40,ES12.4)') "t_ion_thin (at r_orbit)", phion_t_ion_thin*(r_orbit/AU)**2
    write(*,'(A40,ES12.4)') "dP_ion_thin", phion_dp_ion_thin
    write(*,*) ""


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
             !write(*,*) mp,mt,mr, acount, geom_ext(mr,mt,mp)
             
          end do
       end do
    end do

    do mr = MMR2+1, stsec_nr
       geom_ext(mr,:,:) = geom_ext(MMR2,:,:)
    end do

    !stop "testing" 

    

    !
    ! compute flux, t_ion, dp_ion
    !
    do ip = 1, stsec_nphi
       do it = 1, stsec_ntheta

          ! do ir = 1 step separately (coln is different)
          ir = 1

          rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
          phion_coln(ir,it,ip) = 0.5_dp*stsec_n(ir,it,ip)*stsec_delr
          phion_flux(ir,it,ip) = sum( F_ion * solarvals%flux * solarvals%sigma &
               * exp(-solarvals%sigma*phion_coln(ir,it,ip)) ) * (AU/rc)**2
          phion_t_ion(ir,it,ip) = 1.0_dp/phion_flux(ir,it,ip)
          phion_dp_ion(ir,it,ip) = 1.0_dp - exp(-dt/phion_t_ion(ir,it,ip))

          ! 
          do ir = 2 , stsec_nr

             if (geom_ext(ir,it,ip) > 0.0_dp) then
                
                rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
                phion_coln(ir,it,ip) = phion_coln(ir-1,it,ip) &
                     + 0.5_dp*(stsec_n(ir-1,it,ip)+stsec_n(ir,it,ip))*stsec_delr
                phion_flux(ir,it,ip) = sum( F_ion * solarvals%flux * solarvals%sigma &
                     * exp(-solarvals%sigma*phion_coln(ir,it,ip)) ) * (AU/rc)**2 
                phion_t_ion(ir,it,ip) = 1.0_dp/phion_flux(ir,it,ip)
                phion_dp_ion(ir,it,ip) = 1.0_dp - exp(-dt/phion_t_ion(ir,it,ip))

             else

                phion_coln(ir,it,ip) = 1.0e50_dp
                phion_flux(ir,it,ip) = 0.0_dp
                phion_t_ion(ir,it,ip) = 1.0e50_dp
                phion_dp_ion(ir,it,ip) = 0.0_dp

             end if
                          
          end do
       end do
    end do


    
!!$    ! compute stsec_volume
!!$    do ir = 0, stsec_nr
!!$       stsec_rb(ir) = stsec_rmin + real(ir,dp)*stsec_delr
!!$    enddo
!!$    do ir = 1, stsec_nr
!!$       do it = 1, stsec_ntheta
!!$          do ip = 1, stsec_nphi
!!$             stsec_volume(ir,it,ip) = (stsec_rb(ir)**3-stsec_rb(ir-1)**3) * &
!!$                  (cos(stsec_thetamin+real(it-1,dp)*stsec_deltheta)-cos(stsec_thetamin+real(it,dp)*stsec_deltheta)) * &
!!$                  stsec_delphi/3.0_dp
!!$          enddo
!!$       enddo
!!$    enddo
!!$
!!$    do ip = 1, stsec_nphi
!!$       do it = 1, stsec_ntheta
!!$
!!$          ! initial flux entering section
!!$          dA = (cos(stsec_thetamin+real(it-1,dp)*stsec_deltheta)-cos(stsec_thetamin+real(it,dp)*stsec_deltheta)) * &
!!$               stsec_delphi * stsec_rmin**2
!!$          flux(:) = F_ion * solarvals%flux * (AU/stsec_rmin)**2 * dA
!!$
!!$          ! do ir = 1 step separately (coln is different)
!!$          ir = 1
!!$          if (stsec_n(ir,it,ip) > 0) then
!!$             flux2 = flux * exp( -solarvals%sigma*stsec_n(ir,it,ip)*stsec_delr )
!!$             flux_avg(ir,it,ip) = sum(flux-flux2)/(stsec_n(ir,it,ip)*stsec_volume(ir,it,ip))
!!$             flux = flux2
!!$          else
!!$             flux_avg(ir,it,ip) = 0.0_dp
!!$          end if
!!$
!!$          col_avg(ir,it,ip) = 0.5_dp*stsec_n(ir,it,ip)*stsec_delr
!!$
!!$          ! 
!!$          do ir = 2  , stsec_nr
!!$             
!!$             if (stsec_n(ir,it,ip) > 0) then
!!$                flux2 = flux * exp( -solarvals%sigma*stsec_n(ir,it,ip)*stsec_delr )
!!$                flux_avg(ir,it,ip) = sum(flux-flux2)/(stsec_n(ir,it,ip)*stsec_volume(ir,it,ip))
!!$                flux = flux2
!!$             else
!!$                flux_avg(ir,it,ip) = 0.0_dp
!!$             end if
!!$
!!$             col_avg(ir,it,ip) = col_avg(ir-1,it,ip) + 0.5_dp*(stsec_n(ir-1,it,ip)+stsec_n(ir,it,ip))*stsec_delr
!!$             flux = flux*geom_ext(ir,it,ip)
!!$          end do
!!$       end do
!!$    end do
!!$
!!$    where (flux_avg > 0.0_dp)
!!$       t_ion_cell = 1.0_dp/flux_avg
!!$       dp_ion_cell = 1.0_dp - exp(-dt/t_ion_cell)
!!$    elsewhere
!!$       t_ion_cell = 1.0e50_dp
!!$       dp_ion_cell = 0.0_dp
!!$    end where
    


  end subroutine update_photo_ionization



!!$ ****************************************************************************
!!$
!!$                             read/write results
!!$
!!$ ****************************************************************************


  !>  \brief writes ionization arrays to file
  subroutine write_photo_ionization(filename, groupname)

    character(len=*), intent(in) :: filename   !< the filename    
    character(len=*), intent(in) :: groupname  !< optional subgroup within hdf file

    integer :: len

    len = len_trim(filename)

    if (filename((len-2):len) == ".h5") then

       call write_photo_ionization_hdf(filename, groupname)

    else if (filename((len-3):len) == ".txt") then
       call write_photo_ionization_txt(filename)
    end if

  end subroutine write_photo_ionization


  !>  \brief writes ionization arrays to text file
  !>
  !>  columns are phion_coln, phion_flux, phion_t_ion
  subroutine write_photo_ionization_txt(filename)

    character(len=*), intent(in) :: filename   !< the filename 

    character(len=128) :: filename_ion
    integer :: ir, it, ip

    !
    filename_ion = filename(1:len_trim(filename)) // "_photoion.txt"
    write(*,*) "writing photo_ionization to text file: " // trim(filename_ion)

    !
    open(unit=300, file = filename_ion)
    do ir = 1, stsec_nr
       do it = 1, stsec_ntheta
          do ip = 1, stsec_nphi
             write(300,'(11ES15.7)') phion_coln(ir,it,ip), phion_flux(ir,it,ip), phion_t_ion(ir,it,ip)
          enddo
       enddo
    enddo
    close(unit=300)

  end subroutine write_photo_ionization_txt


  !>  \brief write ionization to hdf5 file
  subroutine write_photo_ionization_hdf(filename, groupname)

    use hdf5_utils

    character(len=*), intent(in) :: filename    !< the hdf filename    
    character(len=*), intent(in) :: groupname   !< subgroup within hdf file

    integer(HID_T) :: file_id, loc_id, group_id

    ! 
    if (len_trim(groupname) > 0) then
       write(*,*) "writing photo_ionization to hdf file " // trim(filename) // "/" // trim(groupname)
    else
       write(*,*) "writing photo_ionization to hdf file " // trim(filename)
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
    call hdf_create_group(loc_id, "photo_ion")

    !
    call hdf_write_dataset(loc_id, "photo_ion/flux_avg", phion_flux)
    call hdf_write_dataset(loc_id, "photo_ion/col_avg", phion_coln)
    call hdf_write_dataset(loc_id, "photo_ion/t_ion", phion_t_ion)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion", phion_dP_ion)

    !
    call hdf_write_dataset(loc_id, "photo_ion/t_ion_thin", phion_t_ion_thin)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion_thin", phion_dP_ion_thin)
    
    
    if (len_trim(groupname) > 0) then
       call hdf_close_group(group_id)
    end if

    ! close file
    call hdf_close_file(file_id)
  
  end subroutine write_photo_ionization_hdf

  
!!$ ****************************************************************************
!!$
!!$                                 utilities
!!$
!!$ ****************************************************************************


  !>  \brief H ionization cross section from Hummer and Seaton 1963
  elemental function h2_xsec(x)

    use constants, only: pi, hplnk, eV, E0

    real(dp) :: h2_xsec
    real(dp), intent(in) :: x   !< frequency (\f$s^{-1}\f$) (=\f$c/\lambda\f$)

    real(dp) :: th, y, yt, e1, e2, fy

    th = E0*eV/hplnk
    if (x .lt. th) then
       h2_xsec = 0.0_dp

    else
       y = x/th
       yt = y - 1.0_dp
       e1 = -2.0_dp*pi/sqrt(yt)
       e2 = 4.0_dp - 4.0_dp/sqrt(yt)*atan(sqrt(yt))
       fy = y**(-4) * (1.0_dp-exp(e1))**(-1) * exp(e2)

       h2_xsec = fy*6.3d-22  ! m^2 (from cm^2)

    endif

    return

  end function h2_xsec



end module photo_ionization
