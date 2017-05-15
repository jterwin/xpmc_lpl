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


!!$  !>  \brief Reads in uv file into UVstruct
!!$  subroutine ReadUVstruct(vals)
!!$    
!!$    use subs, only: read_txt_array
!!$    
!!$    type(UVstruct), intent(out) :: vals
!!$    
!!$    real(dp), allocatable :: data_in(:,:)
!!$    real(dp) :: lam_min, lam_max
!!$    
!!$    integer :: nlam
!!$    
!!$    lam_min = 0.0_dp
!!$    lam_max = 95.0_dp
!!$    
!!$    call read_txt_array('../data/solar_uv.dat', data_in)
!!$    
!!$    nlam = 95
!!$    
!!$    vals%nLam = nlam
!!$    allocate(vals%lam(nlam), vals%flux(nlam), vals%sigma(nlam))
!!$    
!!$    vals%lam = 0.5_dp*(data_in(1:nlam,1)+data_in(1:nlam,2))
!!$    vals%flux = data_in(1:nlam,3)*1e4  ! convert per cm^2 to per m^2
!!$    
!!$  end subroutine ReadUVstruct

  
  !>  \brief Reads in uv file into UVstruct
  subroutine ReadUV_bins(lam_edges, vals)

    use subs, only: read_txt_array, locate, interp

    real(dp), intent(in) :: lam_edges(0:)   !< wavelength bin edges (in m)
    type(UVstruct), intent(out) :: vals     !< vals struct (set wavelength and flux)

    real(dp), allocatable :: data_in(:,:), lam_tab(:), cumflux_tab(:)
    integer :: n_bins, n_tab, ib, it
    real(dp) :: lval, rval
    
    n_bins = size(lam_edges) - 1
    !write(*,*) nbins

    vals%nLam = n_bins
    allocate(vals%lam(n_bins), vals%flux(n_bins), vals%sigma(n_bins))
    
    call read_txt_array('../data/solar_uv.dat', data_in)
    data_in(:,1) = data_in(:,1) * 1.0e-9_dp   ! convert nm to m
    data_in(:,2) = data_in(:,2) * 1.0e-9_dp   ! convert nm to m
    data_in(:,3) = data_in(:,3) * 1.0e4_dp    ! convert cm^-2 to m^-2

    ! create list of lambda and integrated flux
    n_tab = size(data_in, 1)
    allocate( lam_tab(0:n_tab), cumflux_tab(0:n_tab) )
    
    lam_tab(0) = 0.0_dp
    cumflux_tab(0) = 0.0_dp
    do it = 1, n_tab
       lam_tab(it) = data_in(it,2)
       cumflux_tab(it) = cumflux_tab(it-1) + data_in(it,3)
    end do

!!$    do it = 0, n_tab
!!$       write(*,*) lam_tab(it), cumflux_tab(it)
!!$    end do

    ! loop through bins, flux is the contribution to integrated flux within each bin
    do ib = 1, n_bins
       vals%lam(ib) = 0.5_dp*(lam_edges(ib-1)+lam_edges(ib))
       call interp(lam_tab, cumflux_tab, lam_edges(ib-1), lval)
       call interp(lam_tab, cumflux_tab, lam_edges(ib), rval)
       vals%flux(ib) = rval - lval
    end do

    deallocate( data_in, lam_tab, cumflux_tab )

  end subroutine ReadUV_bins


  !
  subroutine ReadUV_wood(lam_edges, vals)

    use subs, only: read_txt_array, locate, interp

    real(dp), intent(in) :: lam_edges(0:)   !< wavelength bin edges (in m)
    type(UVstruct), intent(out) :: vals     !< vals struct (set wavelength and flux)

    real(dp), allocatable :: data_in(:,:), lam_tab(:), cumflux_tab(:)
    integer :: n_bins, n_tab, ib, it
    real(dp) :: lval, rval
    
    n_bins = size(lam_edges) - 1
    !write(*,*) nbins

    vals%nLam = n_bins
    allocate(vals%lam(n_bins), vals%flux(n_bins), vals%sigma(n_bins))
    
    call read_txt_array('../data/wood2005_HD209.txt', data_in)
    data_in(:,1) = data_in(:,1) * 1.0e-10_dp   ! convert nm to m
    data_in(:,2) = data_in(:,2) * 1.0e7_dp    ! convert ergs cm^-2 AA^-1 to J m^-2 m^-1

    ! create list of lambda and integrated flux
    n_tab = size(data_in, 1)
    allocate( lam_tab(n_tab), cumflux_tab(n_tab) )
    
    lam_tab(1) = data_in(1,1)
    cumflux_tab(2) = 0.0_dp
    do it = 2, n_tab
       lam_tab(it) = data_in(it,1)
       cumflux_tab(it) = cumflux_tab(it-1) + 0.5_dp*(data_in(it-1,2)+data_in(it,2))*&
            (data_in(it,1)-data_in(it-1,1))
    end do

!!$    do it = 0, n_tab
!!$       write(*,*) lam_tab(it), cumflux_tab(it)
!!$    end do

    ! loop through bins, flux is the contribution to integrated flux within each bin
    do ib = 1, n_bins
       vals%lam(ib) = 0.5_dp*(lam_edges(ib-1)+lam_edges(ib))
       call interp(lam_tab, cumflux_tab, lam_edges(ib-1), lval)
       call interp(lam_tab, cumflux_tab, lam_edges(ib), rval)
       vals%flux(ib) = (rval - lval) / (lam_edges(ib)-lam_edges(ib-1))
    end do

    deallocate( data_in, lam_tab, cumflux_tab )

  end subroutine ReadUV_wood
  


  !>  \brief Reads in Tommi's solution into Sol1Dstruct
  subroutine ReadTommiSol(vals)

    use subs, only: read_txt_array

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
