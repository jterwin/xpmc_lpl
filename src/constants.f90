!
!> \brief some programming and physical constants (mks)
!
module constants

  integer, parameter :: dp = kind(1.0d0)

  !                                                                  
  ! .. geometrical and physical constants in cgs units               
  !                                                                  

  real(dp), parameter :: pi=3.1415926536_dp          !< \f$ \pi \f$
  real(dp), parameter :: sqpi=1.7724538509_dp        !< \f$ \sqrt{\pi} \f$
  real(dp), parameter :: fourpi=12.56637062_dp       !< \f$ 4*\pi \f$
  
  real(dp), parameter :: amu=1.6605389d-27           !< atomic mass unit            
  real(dp), parameter :: rkb=1.3806488d-23           !< Boltzmann's constant            
  real(dp), parameter :: cs=299792458.0_dp           !< speed of light               
  real(dp), parameter :: Gcnst=6.67384d-11           !< Gravitational constant                
  real(dp), parameter :: AU=1.495979d11              !< Astronomical unit 

  real(dp), parameter :: hplnk=6.626205E-34          !< Planck's constant               
  real(dp), parameter :: eV = 1.602176565d-19        !< electon volts in J
  real(dp), parameter :: E0 = 13.60569253_dp         !< Rydberg constant times hc in eV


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
