!> \brief structure and subrouting to read supplementary input files
module ExtFiles

  use constants, only: dp

  type :: UVstruct
     integer :: nLam
     real(dp), allocatable :: lam(:), flux(:), sigma(:)
  end type UVstruct

  type :: Sol1Dstruct
     integer :: nLev
     real(dp), allocatable :: r(:), rho(:), vr(:), T(:), n_H(:) 
  end type Sol1Dstruct

  
contains


  !>  \brief Reads in uv file into UVstruct
  subroutine ReadUVstruct(vals)
    
    use subs, only: ReadTxtArray
    
    type(UVstruct), intent(out) :: vals
    
    real(dp), allocatable :: data_in(:,:)
    real(dp) :: lam_min, lam_max
    
    integer :: nlam
    
    lam_min = 0.0_dp
    lam_max = 95.0_dp
    
    call ReadTxtArray('../data/solar_uv.dat', data_in)
    
    nlam = 95
    
    vals%nLam = nlam
    allocate(vals%lam(nlam), vals%flux(nlam), vals%sigma(nlam))
    
    vals%lam = 0.5_dp*(data_in(1:nlam,1)+data_in(1:nlam,2))
    vals%flux = data_in(1:nlam,3)*1e4  ! convert per cm^2 to per m^2
    
  end subroutine ReadUVstruct

  
  !>  \brief Reads in uv file into UVstruct
  subroutine ReadUV_bins(lam_edges, vals)

    use subs, only: ReadTxtArray, locate, interp

    real(dp), intent(in) :: lam_edges(0:)   !< wavelength bin edges (in m)
    type(UVstruct), intent(out) :: vals     !< vals struct (set wavelength and flux)

    real(dp), allocatable :: data_in(:,:)
    integer :: nbins

    integer :: ib, lb1, lb2
    
    nbins = size(lam_edges) - 1
!!$    write(*,*) nbins

    vals%nLam = nbins
    allocate(vals%lam(nbins), vals%flux(nbins), vals%sigma(nbins))
    
    call ReadTxtArray('../data/solar_uv.dat', data_in)
    data_in(:,1) = data_in(:,1) * 1.0e-9_dp   ! convert nm to m
    data_in(:,2) = data_in(:,2) * 1.0e-9_dp   ! convert nm to m
    data_in(:,3) = data_in(:,3) * 1.0e4_dp    ! convert cm^-2 to m^-2

    do ib = 1, nbins
       vals%lam(ib) = 0.5_dp*(lam_edges(ib-1)+lam_edges(ib))
       
       lb1 = locate(data_in(:,1), lam_edges(ib-1))
       lb2 = locate(data_in(:,1), lam_edges(ib))
       if (lb1 == lb2) then
          vals%flux(ib) = (lam_edges(ib)-lam_edges(ib-1))/(data_in(lb1,2)-data_in(lb1,1))*data_in(lb1,3)
!!$          write(*,'(2F10.5,2I10,2F10.5,20x,F10.5,10x,ES14.3)') lam_edges(ib-1)/1e-9, lam_edges(ib)/1e-9, &
!!$               lb1, lb2, data_in(lb1,1)/1e-9, data_in(lb1,2)/1e-9, &
!!$               (lam_edges(ib)-lam_edges(ib-1))/(data_in(lb1,2)-data_in(lb1,1)), &
!!$               vals%flux(ib)
       else
          vals%flux(ib) = (data_in(lb1,2)-lam_edges(ib-1))/(data_in(lb1,2)-data_in(lb1,1))*data_in(lb1,3) &
               + (lam_edges(ib)-data_in(lb2,1))/(data_in(lb2,2)-data_in(lb2,1))*data_in(lb2,3)
          if ((lb1+1) < lb2) vals%flux(ib) = vals%flux(ib) + sum(data_in((lb1+1):(lb2-1),3))
!!$          write(*,'(2F10.5,2I10,6F10.5,ES14.3)') lam_edges(ib-1)/1e-9, lam_edges(ib)/1e-9, lb1, lb2, &
!!$               data_in(lb1,1)/1e-9, data_in(lb1,2)/1e-9, data_in(lb2,1)/1e-9, data_in(lb2,2)/1e-9, &
!!$               (data_in(lb1,2)-lam_edges(ib-1))/(data_in(lb1,2)-data_in(lb1,1)), &
!!$               (lam_edges(ib)-data_in(lb2,1))/(data_in(lb2,2)-data_in(lb2,1)), &
!!$               vals%flux(ib)
       end if

    end do
    

  end subroutine ReadUV_bins


  !>  \brief Reads in Tommi's solution into Sol1Dstruct
  subroutine ReadTommiSol(vals)

    use subs, only: ReadTxtArray, read_txt_array

    type(Sol1Dstruct) :: vals
    real(dp), allocatable :: data_in(:,:)

    integer :: nLev
    
    !call ReadTxtArray('../data/tommisol.txt', data_in, skiprows=1)
    call read_txt_array('../data/tommisol.txt', data_in, opt_skip_nlines=1)
    
    nLev = size(data_in, dim=1)
    
    vals%nLev = nLev
    allocate(vals%r(nLev), vals%rho(nLev), vals%vr(nLev), vals%T(nLev), vals%n_H(nLev))
    
    vals%r = 1.0_dp/data_in(:,2)
    vals%rho = data_in(:,5)
    vals%vr = data_in(:,4)
    vals%T = data_in(:,3)
    vals%n_H = data_in(:,7)

  end subroutine ReadTommiSol


end module ExtFiles
