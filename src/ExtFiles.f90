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
