!
!> \brief physical parameters for the planet-star system 
!
module params

  use constants
  implicit none


  integer :: N_particles = 100
  real(dp) :: dt = 10.0_dp
  real(dp) :: F_ion = 1.0_dp
  real(dp) :: F_lya = 1.0_dp


  integer :: MAX_STEPS = 10**8


  ! parameters for Jupiter and Sun
  real(dp), parameter :: M_jupiter = 1.8986e27_dp
  real(dp), parameter :: R_jupiter = 69911.0e3_dp
  real(dp), parameter :: M_sun = 1.98855e30_dp
  real(dp), parameter :: R_sun = 6.955e8_dp

  ! parameters for HD209458b
  real(dp), parameter :: M_planet = 0.714_dp*M_jupiter
  real(dp), parameter :: R_planet = 1.38_dp*R_jupiter
  real(dp), parameter :: M_star   = 1.148_dp*M_sun
  real(dp), parameter :: R_star   = 1.146_dp*R_sun
  real(dp), parameter :: R_orbit  = 0.04747_dp*AU
  real(dp), parameter :: theta_inc = 0.06_dp


  ! ok, now some constant for the non-inertial frame
  real(dp), parameter :: w_orbit = sqrt(Gcnst*(M_planet+M_star)/R_orbit**3) !2.0_dp*pi/T_orb
  real(dp), parameter :: alpha = M_planet/(M_planet+M_star)
  real(dp), parameter :: beta = M_star/(M_planet+M_star)


  ! starting values from Tommi
  real(dp), parameter :: r0 = 1.75_dp*R_planet
  real(dp), parameter :: T0 = 11627.85_dp
  real(dp), parameter :: n0 = 9.2917e13_dp

  !
  real(dp), parameter :: rt = 21.75_dp*R_planet


  !
  real(dp), parameter :: vt0 = sqrt(rkb*T0/amu)
  real(dp), parameter :: lam0 = (Gcnst*M_planet*amu)/(r0*rkb*T0)
  real(dp), parameter :: H0 = r0/lam0
  real(dp), parameter :: v_esc = sqrt(2.0_dp*Gcnst*M_planet/rt)


  real(dp), parameter :: A0 = 6.265e8_dp
  real(dp), parameter :: f0 = 0.4164_dp
  real(dp), parameter :: lambda0 = 1215.67e-10_dp
  real(dp), parameter :: gamma_v = A0*lambda0/(4.0_dp*pi)
  real(dp), parameter :: sigma_v0 = e**2*f0/(4*epsilon_0*m_e*c_0)*lambda0



end module params
