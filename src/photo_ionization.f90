!
!> \brief module to handle photo-ionization
!
module photo_ionization

  use constants, only: dp
  use regnum, ONLY: plrtp_nr, plrtp_ntheta, plrtp_nphi
  implicit none

  !
  real(dp) :: flux_avg(plrtp_nr,plrtp_ntheta,plrtp_nphi)      !< average solar energy flux in each cell
  real(dp) :: col_avg(plrtp_nr,plrtp_ntheta,plrtp_nphi)       !< average column density in each cell
  real(dp) :: t_ion_cell(plrtp_nr,plrtp_ntheta,plrtp_nphi)    !< average ionization lifetime
  real(dp) :: dP_ion_cell(plrtp_nr,plrtp_ntheta,plrtp_nphi)   !< probabilty of ionization for a time step

  !
  real(dp) :: t_ion_thin    !< ionization lifetime at 1 AU without shielding
  real(dp) :: dP_ion_thin   !< probability of ionization for each time-step at 1AU

contains


  !
  !> \brief return logical true/false if particle is ionized this time step
  !
  function is_ionized(x, r, rs)

    use constants, ONLY: AU
    use params, ONLY: r0, rt, r_orbit, dt

    use regnum, ONLY: locate_cell_index

    logical :: is_ionized
    real(dp), intent(in) :: x(3)   !< particle position relative to planet
    real(dp), intent(in) :: r      !< distance from planet center
    real(dp), intent(in) :: rs     !< distance from star

    integer :: indr, indt, indp

    real(dp) :: t_ion, dp, ran

    if (r > r0 .and. r < rt) then

       ! lookup tion
       call locate_cell_index(x,r,indr,indt,indp)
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


  !
  !> \brief initial ionization
  !
  subroutine init_ionization()

    use constants, ONLY: cs
    use params, ONLY: F_ion, dt
    use ExtFiles, only: UVstruct, ReadUVstruct

    real(dp), parameter :: lam_min = 0.0_dp, lam_max = 95.0_dp

    integer :: ilam
    type(uvstruct) :: solarvals

    ! read in some external data sets
    call ReadUVstruct(solarvals)
    do ilam = 1,solarvals%nlam
       solarvals%sigma(ilam) = h2_xsec(cs/solarvals%lam(ilam)*1.0d9)*1e-4
    end do




    t_ion_thin = 1.0_dp / (F_ion*sum(solarvals%flux*solarvals%sigma))
    dP_ion_thin = 1.0_dp - exp(-dt/t_ion_thin)

    write(*,*) ""
    write(*,'(A30,ES12.4)') "average ionization cross section", sum(solarvals%sigma)/solarvals%nLam
    write(*,'(A30,ES12.4)') "avearage photon flux", sum(solarvals%flux)
    write(*,'(A30,ES12.4)') "t_ion_thin (at 1 Au)", t_ion_thin
    write(*,'(A30,ES12.4)') "dP_ion_thin", dp_ion_thin
    write(*,*) ""


  end subroutine init_ionization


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

    use constants, ONLY: AU, cs
    use params, ONLY: r_planet, r0, rt, r_orbit, F_ion, dt
    use regnum, ONLY: locate_cell_index, plrtp_n

    use ExtFiles, only: UVstruct, ReadUVstruct, Sol1Dstruct, ReadTommiSol
    use subs, only: interp

!!$    integer :: NNX = 1000, NNY = 1000, NNZ = 1000
!!$    integer :: NNX = 400, NNY = 400, NNZ = 400
    integer :: NNX = 200, NNY = 200, NNZ = 200

    real(dp) :: delx, dely, delz, delA
    real(dp) :: xyz(3), r, xyzs(3), rs, colN

    type(uvstruct) :: solarvals
    type(Sol1Dstruct) :: tommisol

    integer :: ix, iy, iz, mx1, mx2
    real(dp) :: n1, n2, tinv
    integer :: indr, indt, indp
    integer :: counts_avg(plrtp_nr,plrtp_ntheta,plrtp_nphi)

!!$    integer :: ir, ip, it


    write(*,*) ""
    write(*,*) "updating ionization rate"

    ! read in some external data sets
    call ReadUVstruct(solarvals)
    solarvals%sigma(:) = h2_xsec(cs/solarvals%lam(:)*1.0d9)
    call ReadTommiSol(tommisol)
!!$    do ilam = 1,solarvals%nlam
!!$       !write(*,'(F12.4,ES14.4,ES14.4)') solarvals%lam(ilam), solarvals%flux(ilam), solarvals%sigma(ilam)
!!$    end do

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

    ! zero sums
    flux_avg(:,:,:) = 0.0_dp
    col_avg(:,:,:) = 0.0_dp
    counts_avg(:,:,:) = 0

    delx = 2.0*rt/NNX
    dely = 2.0*rt/NNY
    delz = 2.0*rt/NNZ
    delA = dely*delz

    ! start the loop
    !!ix = ceiling(NNX/4.0)
    iy = ceiling(NNY/4.0)
    iz = ceiling(NNZ/4.0)
    iz = 132

    do iz = 1,NNZ
       xyz(3) = (iz-0.5_dp)*delz - rt
       if (mod(iz,10) == 0) write(*,*) iz

       do iy = 1,NNY
          xyz(2) = (iy-0.5_dp)*dely - rt

          ! check inside circle
          if (xyz(2)**2 + xyz(3)**2 < rt**2) then
             
             n1 = 0.0_dp
             n2 = 0.0_dp
             colN = 0.0_dp

!!$             write(*,'(4ES12.4)') xyz , rt
!!$             write(*,'(4ES12.4)') sqrt(rt**2-xyz(2)**2-xyz(3)**2) , &
!!$                  sqrt(rt**2-xyz(2)**2-xyz(3)**2), rt
!!$             write(*,*) floor( ( rt - sqrt(rt**2-xyz(2)**2-xyz(3)**2) ) / delx), &
!!$                  ceiling( ( rt + sqrt(rt**2-xyz(2)**2-xyz(3)**2) ) / delx)

             mx1 = floor( ( rt - sqrt(rt**2-xyz(2)**2-xyz(3)**2) ) / delx + 0.5_dp)
             mx2 = ceiling( ( rt + sqrt(rt**2-xyz(2)**2-xyz(3)**2) ) / delx + 0.5_dp)
!!$             write(*,'(A,I0,A,I0,A,I0)') "mx from ", mx1, " to ", mx2, ", where NNX = ", NNX
!!$             stop

             do ix = mx1,mx2
                xyz(1) = (ix-0.5_dp)*delx - rt

                r = sqrt(sum(xyz(:)**2))
                xyzs(1) = xyz(3) + R_orbit
                rs = sqrt(sum(xyzs(:)**2))

                if (r < r_planet) then

                   colN = 1.0e50_dp !huge(1.0_dp)
                   !write(*,'(3I5,2F7.1,3ES12.3)') -2, -2, -2, r/r_planet, rs/r_planet, &
                   !     colN, exp(-colN)

                else if (r < r0) then
                   n1 = n2
!!$                   indr = locate(tommisol%r, r/r_planet)
!!$                   n2 = tommisol%n_H(indr)
                   call interp(tommisol%r, tommisol%n_H, r/R_planet, n2)
                   colN = colN + 0.5_dp*(n1+n2)*delx
                   tinv = sum(solarvals%flux*solarvals%sigma*exp(-colN*solarvals%sigma))*(AU/rs)**2

                   !write(*,'(I5,2ES14.3)') indr, n1, n2
!!$                write(*,'(4I5,2F7.1,3ES12.3)') iz, indr, -1, -1, r/r_planet, rs/r_planet, &
!!$                     colN, (t_ion_thin*(rs/AU)**2)*tinv !, flux_avg(indr,indt,indp)

                else if (r < rt) then
                   n1 = n2
                   call locate_cell_index(xyz,r,indr,indt,indp)
                   n2 = plrtp_n(indr,indt,indp)
                   
!!$                   if (colN < 1.0e50_dp) then
!!$                      colN = colN + 0.5_dp*(n1+n2)*delx
!!$                      tinv = sum(solarvals%flux*solarvals%sigma*exp(-colN*solarvals%sigma))*(AU/rs)**2
!!$                      flux_avg(indr,indt,indp) = flux_avg(indr,indt,indp) + tinv
!!$                      col_avg(indr,indt,indp) = col_avg(indr,indt,indp) + colN
!!$                      counts_avg(indr,indt,indp) = counts_avg(indr,indt,indp) + 1
!!$                   else
!!$                      tinv = 0.0_dp
!!$                      flux_avg(indr,indt,indp) = 0
!!$                      col_avg(indr,indt,indp) = col_avg(indr,indt,indp) + colN
!!$                      counts_avg(indr,indt,indp) = counts_avg(indr,indt,indp) + 1
!!$                   endif

                   colN = colN + 0.5_dp*(n1+n2)*delx
                   tinv = sum(solarvals%flux*solarvals%sigma*exp(-colN*solarvals%sigma))*(AU/rs)**2
                   flux_avg(indr,indt,indp) = flux_avg(indr,indt,indp) + tinv
                   col_avg(indr,indt,indp) = col_avg(indr,indt,indp) + colN
                   counts_avg(indr,indt,indp) = counts_avg(indr,indt,indp) + 1

!!$                write(*,'(4I5,2F7.1,3ES12.3)') ix, indr, indt, indp, r/r_planet, xyz(1)/r_planet, &
!!$                     colN, (t_ion_thin*(rs/AU)**2)*tinv, flux_avg(indr,indt,indp)

                   !else  !r>rt
                   !write(*,*) 0

                endif

             enddo

          endif

       enddo
    enddo


!!$    ! scale to average (where needed if NNX,NNy,NNz are too small, otherwise possible divide by zero)
!!$    where (counts_avg > 0)
!!$       flux_avg = flux_avg/counts_avg
!!$       col_avg = col_avg/counts_avg
!!$       t_ion_cell = (1.0_dp/F_ion)/flux_avg
!!$    elsewhere
!!$       flux_avg = 0.0_dp
!!$       col_avg = 0.0_dp
!!$       t_ion_cell = huge(1.0_dp)
!!$    endwhere


    where (counts_avg > 0)
       flux_avg = flux_avg/counts_avg
       col_avg = col_avg/counts_avg
    elsewhere
       flux_avg = 0.0_dp
       col_avg = 1.0e50_dp
    end where
    where (flux_avg > 0)
       t_ion_cell = (1.0_dp/F_ion)/flux_avg
       dP_ion_cell = 1.0_dp - exp(-dt/t_ion_cell)
    elsewhere
       t_ion_cell = 0.0_dp
       dP_ion_cell = 0.0_dp
    end where

!!$    do ir = 1, plrtp_nr
!!$       do it = 1, plrtp_ntheta
!!$          do ip = 1, plrtp_nphi
!!$             if (counts_avg(ir,it,ip) > 0) then
!!$                flux_avg(ir,it,ip) = flux_avg(ir,it,ip)/real(counts_avg(ir,it,ip),dp)
!!$                col_avg(ir,it,ip) = col_avg(ir,it,ip)/real(counts_avg(ir,it,ip),dp)
!!$                t_ion_cell(ir,it,ip) = (1.0_dp/F_ion)/flux_avg(ir,it,ip)
!!$                dP_ion_cell(ir,it,ip) = 1.0_dp - exp(-dt/t_ion_cell(ir,it,ip))
!!$             else
!!$                write(*,*) "shouldnt be here ", ir, it, ip
!!$                flux_avg(ir,it,ip) = 0.0_dp
!!$                col_avg(ir,it,ip) = 1.0e50_dp
!!$                t_ion_cell(ir,it,ip) = 1.0e50_dp
!!$                dP_ion_cell(ir,it,ip) = 0.0_dp
!!$             end if
!!$          end do
!!$       end do
!!$    end do


!!$    ! compute used quatities
!!$    t_ion_cell(:,:,:) = (1.0_dp/F_ion)/flux_avg(:,:,:)
!!$    dP_ion_cell(:,:,:) = 1.0_dp - exp(-dt/t_ion_cell(:,:,:))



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
    character(len=*), intent(in), optional :: groupname  !< optional subgroup within hdf file

    integer :: len

    len = len_trim(filename)
    !write(*,*) "len = ", len
    !write(*,*) filename

    if (filename((len-2):len) == ".h5") then

       if (present(groupname)) then
          call write_ionization_hdf(filename, groupname)
       else

          call write_ionization_hdf(filename)
       end if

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

    integer :: ir, it, ip

    write(*,*) "writing ionization to text file"

    !
    open(unit=300, file = './data/results_cell_tion.txt')
    do ir = 1, plrtp_nr
       do it = 1, plrtp_ntheta
          do ip = 1, plrtp_nphi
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

    character(len=*), intent(in) :: filename   !< the filename    
    character(len=*), intent(in), optional :: groupname  !< optional subgroup within hdf file

    integer(HID_T) :: file_id, loc_id, group_id
    logical :: link_exists
    integer :: hdferr


    ! 
    write(*,*) "writing to hdf file " // filename

    ! open file
    call hdf_open_file(file_id,  filename, STATUS='OLD', ACTION='WRITE')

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


    call hdf_create_group(loc_id, "photo_ion")

    call hdf_write_dataset(loc_id, "photo_ion/t_ion", t_ion_cell)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion", dP_ion_cell)
    call hdf_write_dataset(loc_id, "photo_ion/flux_avg", flux_avg)
    call hdf_write_dataset(loc_id, "photo_ion/col_avg", col_avg)

    call hdf_write_dataset(loc_id, "photo_ion/t_ion_thin", t_ion_thin)
    call hdf_write_dataset(loc_id, "photo_ion/dp_ion_thin", dP_ion_thin)

    call hdf_close_file(file_id)

!!$
!!$    ! write t_ion_cell
!!$    write(*,*) "a"
!!$    rank = 3
!!$    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi /)
!!$    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
!!$    call H5Dcreate_f(group_id, "t_ion", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
!!$    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, t_ion_cell, dims(1:rank), hdferr)
!!$    call H5Dclose_f(dset_id, hdferr)
!!$
!!$    ! write dP_ion_cell
!!$    write(*,*) "b"
!!$    rank = 3
!!$    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi /)
!!$    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
!!$    call H5Dcreate_f(group_id, "dp_ion", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
!!$    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, dP_ion_cell, dims(1:rank), hdferr)
!!$    call H5Dclose_f(dset_id, hdferr)
!!$
!!$    ! write flux_avg
!!$    write(*,*) "c"
!!$    rank = 3
!!$    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi /)
!!$    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
!!$    call H5Dcreate_f(group_id, "flux_avg", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
!!$    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, flux_avg, dims(1:rank), hdferr)
!!$    call H5Dclose_f(dset_id, hdferr)
!!$
!!$    ! write col_avg
!!$    write(*,*) "d"
!!$    rank = 3
!!$    dims(1:rank) = (/ plrtp_nr, plrtp_ntheta, plrtp_nphi /)
!!$    call H5Screate_simple_f(rank, dims(1:rank), dspace_id, hdferr)
!!$    call H5Dcreate_f(group_id, "col_avg", H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
!!$    call H5Dwrite_f(dset_id, H5T_NATIVE_DOUBLE, col_avg, dims(1:rank), hdferr)
!!$    call H5Dclose_f(dset_id, hdferr)
!!$
!!$
!!$    ! Close FORTRAN interface.
!!$    call H5Gclose_f(group_id, hdferr)
!!$    call H5Fclose_f(file_id, hdferr)
!!$
!!$    !call H5close_f(hdferr)
!!$    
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
