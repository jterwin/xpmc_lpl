!
!> \brief some programming and physical constants (mks)
!
module constants

  integer, parameter :: dp = kind(1.0d0)

  !                                                                  
  ! .. geometrical and physical constants in cgs units               
  !                                                                  

  real(dp), parameter :: pi = 3.1415926536_dp               !< \f$ \pi \f$
  real(dp), parameter :: sqpi = 1.7724538509_dp             !< \f$ \sqrt{\pi} \f$
  real(dp), parameter :: fourpi = 12.56637062_dp            !< \f$ 4*\pi \f$
  
  real(dp), parameter :: rkb = 1.38064852e-23_dp            !< Boltzmann's constant (J k^-1)
  real(dp), parameter :: c_0 = 299792458.0_dp               !< speed of light (m s^-1)
  real(dp), parameter :: Gcnst = 6.67408e-11_dp             !< Gravitational constant (m^3 kg^-1 s^-2)
  real(dp), parameter :: hplnk = 6.6262070040e-34_dp        !< Planck's constant (J s)

  real(dp), parameter :: mu_0 = 4.0e-7_dp*pi                !< magnetic constant (N A^-2)
  real(dp), parameter :: epsilon_0 = 1.0_dp/(mu_0*c_0**2)   !< electric constant (F m^-1): 8.85418781762e-12
  real(dp), parameter :: e = 1.6021766208e-19_dp            !< electric charge (C)

  real(dp), parameter :: amu = 1.660539040e-27_dp           !< atomic mass unit (kg)
  real(dp), parameter :: m_e = 9.10938356e-31_dp            !< electron mass (kg)
  real(dp), parameter :: m_p = 1.672621898e-27_dp           !< proton mass (kg)
  real(dp), parameter :: m_H = m_p + m_e

  
  real(dp), parameter :: eV = 1.6021766208d-19              !< electon volts in J
  real(dp), parameter :: E0 = 13.605693009_dp               !< Rydberg constant times hc in eV (Rinf_x_hc
  
  real(dp), parameter :: AU = 1.495979d11                   !< Astronomical unit
  real(dp), parameter :: parsec = 648000.0_dp*AU/pi         !< parsec


  real(dp), parameter :: rds = 180.0_dp/pi           !< degree to radian conversion

  ! still have these i guess
  real(dp), parameter :: zero  = 0.0_dp
  real(dp), parameter :: half  = 0.5_dp
  real(dp), parameter :: one   = 1.0_dp
  real(dp), parameter :: two   = 2.0_dp
  real(dp), parameter :: three = 3.0_dp
  real(dp), parameter :: four  = 4.0_dp
  real(dp), parameter :: five  = 5.0_dp
  real(dp), parameter :: six   = 6.0_dp
  real(dp), parameter :: seven = 7.0_dp
  real(dp), parameter :: eight = 8.0_dp
  real(dp), parameter :: nine  = 9.0_dp
  real(dp), parameter :: ten   = 10.0_dp


end module constants
