!
!>  \brief compute the force due to scattering of Lyman-alpha
!
module photo_pressure

  use constants, only: dp
  use regnum, only: stsec_nr, stsec_ntheta, stsec_nphi, stsec_nv

  implicit none



contains

  !
  !>  \brief updates the force arrays
  !
  !>  \todo
  !>   - fill in
  !
  subroutine update_photo_pressure()

    use constants, only: c_0
    use params, only: lambda0
    use regnum, only: stsec_vmin, stsec_delv
    use ExtFiles, only: UVstruct, ReadUV_bins
    
    real(dp) :: v(0:stsec_nv), vc(stsec_nv)
    real(dp) :: lambda(0:stsec_nv)
    integer :: iv

    type(UVstruct) :: solarvals

    v(0) = stsec_vmin
    do iv = 1, stsec_nv
       v(iv) = stsec_vmin + real(iv,dp)*stsec_delv
       vc(iv) = stsec_vmin + (real(iv)-0.5_dp)*stsec_delv
    end do
    lambda(:) = lambda0 * (1.0_dp + v(:)/c_0)
    
    call ReadUV_bins(lambda, solarvals)




    
    
  end subroutine update_photo_pressure


end module photo_pressure
