module ExtFiles

  use constants, only: dp

  type :: UVstruct
     integer :: nLam
     real(dp), allocatable :: lam(:), flux(:), sigma(:)
  end type UVstruct

  
contains


  subroutine ReadUVstruct(vals)

    use subs, only: ReadTxtArray
    
    type(UVstruct), intent(out) :: vals

    real(dp), allocatable :: data_in(:,:)
    real(dp) :: lam_min, lam_max

    integer :: nlam

    lam_min = 0.0_dp
    lam_max = 95.0_dp

    call ReadTxtArray('data/solar_uv.dat', data_in)

    nlam = 95
    
    vals%nLam = nlam
    allocate(vals%lam(nlam), vals%flux(nlam), vals%sigma(nlam))
    
    vals%lam = 0.5_dp*(data_in(1:nlam,1)+data_in(1:nlam,2))
    vals%flux = data_in(1:nlam,3)

    

  end subroutine ReadUVstruct
  





end module ExtFiles
