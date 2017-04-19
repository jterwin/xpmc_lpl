!
!> \brief module to handle photo-ionization
!
module photo_ionization

  use constants, only: dp
  use regnum, ONLY: stsec_nr, stsec_ntheta, stsec_nphi
  implicit none

  !
  real(dp) :: flux_avg(stsec_nr,stsec_ntheta,stsec_nphi)      !< average solar energy flux in each cell
  real(dp) :: col_avg(stsec_nr,stsec_ntheta,stsec_nphi)       !< average column density in each cell
  real(dp) :: t_ion_cell(stsec_nr,stsec_ntheta,stsec_nphi)    !< average ionization lifetime
  real(dp) :: dP_ion_cell(stsec_nr,stsec_ntheta,stsec_nphi)   !< probabilty of ionization for a time step

  !
  real(dp) :: t_ion_thin    !< ionization lifetime at 1 AU without shielding
  real(dp) :: dP_ion_thin   !< probability of ionization for each time-step at 1AU

contains


  !
  !> \brief return logical true/false if particle is ionized this time step
  !
  function is_ionized(xs, rs)

    use constants, only: AU
    use params, only: r0, rt, dt
    use regnum, only: locate_stsec_index

    logical :: is_ionized
    real(dp), intent(in) :: xs(3)   !< particle position relative to star
    real(dp), intent(in) :: rs      !< distance from star

    integer :: indr, indt, indp

    real(dp) :: t_ion, dp, ran


    call locate_stsec_index(xs, rs, indr, indt, indp)
    
    if ( (indr > 0) .and. (indt > 0) .and. (indp > 0) ) then
       t_ion = t_ion_cell(indr,indt,indp)
       dp = dP_ion_cell(indr,indt,indp)
    else
       ! thin limit
       t_ion = t_ion_thin * (rs/AU)**2
       dp = 1-exp(-dt/t_ion)
       !write(*,*) rs/AU, dp
    endif

    call random_number(ran)

    if (ran .lt. dp) then
       is_ionized = .true.
    else
       is_ionized = .false.
    endif

    return

  end function is_ionized


!!$  !
!!$  !> \brief initial ionization
!!$  !
!!$  subroutine init_ionization()
!!$
!!$    use constants, ONLY: c_0, AU
!!$    use params, ONLY: F_ion, dt, R_orbit
!!$    use ExtFiles, only: UVstruct, ReadUVstruct
!!$
!!$    !real(dp), parameter :: lam_min = 0.0_dp, lam_max = 95.0_dp
!!$
!!$    integer :: ilam
!!$    type(uvstruct) :: solarvals
!!$
!!$    ! read in some external data sets
!!$    call ReadUVstruct(solarvals)
!!$    do ilam = 1,solarvals%nlam
!!$       solarvals%sigma(ilam) = h2_xsec(c_0/solarvals%lam(ilam)*1.0d9)*1e-4
!!$    end do
!!$
!!$
!!$
!!$
!!$    t_ion_thin = 1.0_dp / (F_ion*sum(solarvals%flux*solarvals%sigma))
!!$    dP_ion_thin = 1.0_dp - exp(-dt/t_ion_thin)
!!$
!!$    write(*,*) ""
!!$    write(*,'(A30,ES12.4)') "average ionization cross section", sum(solarvals%sigma)/solarvals%nLam
!!$    write(*,'(A30,ES12.4)') "avearage photon flux", sum(solarvals%flux)
!!$    write(*,'(A30,ES12.4)') "t_ion_thin (at 1 Au)", t_ion_thin
!!$    write(*,'(A30,ES12.4)') "dP_ion_thin", dp_ion_thin
!!$    write(*,*) ""
!!$
!!$    t_ion_cell(:,:,:) = t_ion_thin*(AU/R_orbit)**2
!!$
!!$
!!$  end subroutine init_ionization


  !
  !>  \brief updates ionization rates based on new corona profile
  !
  !>  Assuming regnum::plrtp_n has been updated, the following are update
  !>   - ::flux_avg
  !>   - ::col_avg
  !>   - ::t_ion_cell
  !>   - ::dp_ion_cell
  !>   - ::t_ion_thin
  !>   - ::dp_ion_thin
  !>  Uses Tommi's solution below simulation domain.
  !
  !>  \todo
  !>   - check for IEEE_INVALID_FLAG IEEE_DIVIDE_BY_ZERO
  !
  subroutine update_ionization()

    use constants, ONLY: AU, c_0, pi, hplnk, eV, E0
    use params, ONLY: r_planet, r0, rt, r_orbit, F_ion, dt
    use regnum, ONLY: locate_stsec_index, stsec_n, stsec_rmin, stsec_thetamin, stsec_phimin, &
         stsec_delr, stsec_deltheta, stsec_delphi

    use ExtFiles, only: UVstruct, ReadUV_bins
    use subs, only: interp, gauleg

    integer, parameter :: nLam = 92
    integer :: il
    real(dp) :: lambda(0:nLam), sig_gl(5), lam_gl(5), w_gl(5)
    type(uvstruct) :: solarvals
    !type(Sol1Dstruct) :: tommisol

    integer :: ir, it, ip

    real(dp) :: dA, x(3), r, theta, phi
    real(dp), allocatable :: flux(:), flux2(:)

    real(dp) :: stsec_rb(0:stsec_nr), stsec_volume(stsec_nr,stsec_ntheta,stsec_nphi)

    real(dp) :: geom_ext(stsec_nr,stsec_ntheta,stsec_nphi)
    
    
    integer :: MMR1, MMR2, MMT1, MMT2, MMP1, MMP2
    integer :: mr, mt, mp
    real(dp) :: rmin, tmin, pmin, rsc, thetac, phic, xc, yc, zc, rc
    integer :: acount
    integer, parameter :: nbref = 10

    

    write(*,*) ""
    write(*,*) "updating ionization rate"

    ! compute lambda and get flux
    do il = 0, nLam-1
       lambda(il) = real(il,dp)*1e-9
    enddo
    lambda(92) = hplnk*c_0/(E0*ev)
    call ReadUV_bins(lambda, solarvals)

    ! compute sigma (
    do il = 1, nLam
       call gauleg(lambda(il-1), lambda(il), lam_gl, w_gl)
       solarvals%sigma(il) = sum(h2_xsec(c_0/lam_gl)*w_gl)/(lambda(il)-lambda(il-1))
    end do
    
    do il = 1,solarvals%nlam
       write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(il)/1e-9, solarvals%flux(il), solarvals%sigma(il)
    end do
    allocate( flux(solarvals%nLam), flux2(solarvals%nLam) )
       

    !call ReadTommiSol(tommisol)

    ! update thin limits
    t_ion_thin = 1.0_dp / (F_ion*sum(solarvals%flux*solarvals%sigma))
    dP_ion_thin = 1.0_dp - exp(-dt/t_ion_thin)

    write(*,*) ""
    write(*,'(A40,ES12.4)') "average ionization cross section", sum(solarvals%flux*solarvals%sigma)/sum(solarvals%flux)
    write(*,'(A40,ES12.4)') "avearage photon flux", sum(solarvals%flux)*(AU/r_orbit)**2
    write(*,'(A40,ES12.4)') "t_ion_thin (at 1 Au)", t_ion_thin
    write(*,'(A40,ES12.4)') "t_ion_thin (at r_orbit)", t_ion_thin*(r_orbit/AU)**2
    write(*,'(A40,ES12.4)') "dP_ion_thin", dp_ion_thin
    write(*,*) ""


    ! compute stsec_volume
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


    ! compute geom_ext (extinction due to planet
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
       
    !stop "testing done"



    ! compute flux, t_ion, dp_ion
    do ip = 1, stsec_nphi
       do it = 1, stsec_ntheta


          flux(:) = F_ion * solarvals%flux

          ! do ir = 1 step separately (coln is different)
          ir = 1

          rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
          col_avg(ir,it,ip) = 0.5_dp*stsec_n(ir,it,ip)*stsec_delr
          flux_avg(ir,it,ip) = sum( flux * solarvals%sigma * exp(-solarvals%sigma*col_avg(ir,it,ip)) ) &
               * (AU/rc)**2
          t_ion_cell(ir,it,ip) = 1.0_dp/flux_avg(ir,it,ip)
          dp_ion_cell(ir,it,ip) = 1.0_dp - exp(-dt/t_ion_cell(ir,it,ip))

          ! 
          do ir = 2 , stsec_nr

             if (geom_ext(ir,it,ip) > 0.0_dp) then
                
                rc = stsec_rmin + (real(ir,dp)-0.5_dp)*stsec_delr
                col_avg(ir,it,ip) = col_avg(ir-1,it,ip) &
                     + 0.5_dp*(stsec_n(ir-1,it,ip)+stsec_n(ir,it,ip))*stsec_delr
                flux_avg(ir,it,ip) = sum( flux * solarvals%sigma * exp(-solarvals%sigma*col_avg(ir,it,ip)) ) &
                     * (AU/rc)**2 !* geom_ext(ir,it,ip)
                t_ion_cell(ir,it,ip) = 1.0_dp/flux_avg(ir,it,ip)
                dp_ion_cell(ir,it,ip) = 1.0_dp - exp(-dt/t_ion_cell(ir,it,ip))

             else

                col_avg(ir,it,ip) = 1.0e50_dp
                flux_avg(ir,it,ip) = 0.0_dp
                t_ion_cell(ir,it,ip) = 1.0e50_dp
                dp_ion_cell(ir,it,ip) = 0.0_dp

             end if
                          
          end do
       end do
    end do

    where (flux_avg > 0.0_dp)
       t_ion_cell = 1.0_dp/flux_avg
       dp_ion_cell = 1.0_dp - exp(-dt/t_ion_cell)
    elsewhere
       t_ion_cell = 1.0e50_dp
       dp_ion_cell = 0.0_dp
    end where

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
    


  end subroutine update_ionization



!!$ ****************************************************************************
!!$
!!$                             read/write results
!!$
!!$ ****************************************************************************


  !
  !>  \brief writes ionization arrays to file
  !
  subroutine write_ionization(filename, groupname)

    character(len=*), intent(in) :: filename   !< the filename    
    character(len=*), intent(in) :: groupname  !< optional subgroup within hdf file

    integer :: len

    len = len_trim(filename)

    if (filename((len-2):len) == ".h5") then

       call write_ionization_hdf(filename, groupname)

    else if (filename((len-3):len) == ".txt") then
       call write_ionization_txt(filename)
    end if

  end subroutine write_ionization


  !
  !>  \brief writes ionization arrays to text file
  !
  !>  columns are t_ion_cell, flux_avg, col_avg
  !
  subroutine write_ionization_txt(filename)

    character(len=*), intent(in) :: filename   !< the filename 

    character(len=128) :: filename_ion
    integer :: ir, it, ip

    !
    filename_ion = filename(1:len_trim(filename)) // "_photoion.txt"
    write(*,*) "writing photoionization to text file: " // trim(filename_ion)

    !
    open(unit=300, file = filename_ion)
    do ir = 1, stsec_nr
       do it = 1, stsec_ntheta
          do ip = 1, stsec_nphi
             write(300,'(11ES15.7)') t_ion_cell(ir,it,ip), flux_avg(ir,it,ip), col_avg(ir,it,ip)
          enddo
       enddo
    enddo
    close(UNIT=300)

  end subroutine write_ionization_txt


  !
  !>  \brief write ionization to hdf5 file
  !
  subroutine write_ionization_hdf(filename, groupname)

    use hdf5_utils

    character(len=*), intent(in) :: filename    !< the hdf filename    
    character(len=*), intent(in) :: groupname   !< subgroup within hdf file

    integer(HID_T) :: file_id, loc_id, group_id

    ! 
    if (len_trim(groupname) > 0) then
       write(*,*) "writing ionization to hdf file " // trim(filename) // "/" // trim(groupname)
    else
       write(*,*) "writing ionization to hdf file " // trim(filename)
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
    call hdf_write_dataset(loc_id, "photo_ion/t_ion", t_ion_cell)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion", dP_ion_cell)
    call hdf_write_dataset(loc_id, "photo_ion/flux_avg", flux_avg)
    call hdf_write_dataset(loc_id, "photo_ion/col_avg", col_avg)

    !
    call hdf_write_dataset(loc_id, "photo_ion/t_ion_thin", t_ion_thin)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion_thin", dP_ion_thin)
    
    
    if (len_trim(groupname) > 0) then
       call hdf_close_group(group_id)
    end if

    ! close file
    call hdf_close_file(file_id)
  
  end subroutine write_ionization_hdf

  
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
