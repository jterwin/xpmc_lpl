MODULE constants

  integer, parameter :: dp = kind(1.d0)

  !                                                                  
  ! .. geometrical and physical constants in cgs units               
  !                                                                  

  DOUBLE PRECISION, PARAMETER :: pi=3.14159265359d0        ! pi   
  DOUBLE PRECISION, PARAMETER :: sqpi=1.77245385091d0      ! SQRT(pi)                       
  DOUBLE PRECISION, PARAMETER :: fourpi=12.5663706144d0    ! 4 * pi                        
  DOUBLE PRECISION, PARAMETER :: amu=1.6605389d-27         ! atomic mass unit            
  DOUBLE PRECISION, PARAMETER :: rkb=1.3806488d-23         ! Boltzmann's constant            
  DOUBLE PRECISION, PARAMETER :: cs=299792458.0d0          ! speed of light               
  DOUBLE PRECISION, PARAMETER :: Gcnst=6.67384d-11         ! Gravitational constant                
  DOUBLE PRECISION, PARAMETER :: AU=1.495979d11            ! Astronomical unit 

  DOUBLE PRECISION, PARAMETER :: hplnk=6.626205E-34    ! Planck's constant               
  DOUBLE PRECISION, PARAMETER :: eV = 1.602176565d-19  ! electon volts in J
  DOUBLE PRECISION, PARAMETER :: E0 = 13.60569253d0    ! Rydberg constant times hc in eV


  !DOUBLE PRECISION, PARAMETER :: crs0=2.654E-2         ! atomic cross section 
  !DOUBLE PRECISION, PARAMETER :: crad2=1.43883         ! hplnk*cs/rkb                  
  !DOUBLE PRECISION, PARAMETER :: hc=1.986468E-16       ! hplnk*cs                     
  !DOUBLE PRECISION, PARAMETER :: hc2=5.955282E-06      ! hplnk*cs*cs                   
  !DOUBLE PRECISION, PARAMETER :: hck=1.43883           ! crad2                       
  !DOUBLE PRECISION, PARAMETER :: nlosch=2.686E19       ! Loschmidt's number            
  !DOUBLE PRECISION, PARAMETER :: rgas = rkb/amu        ! Gas constant

  DOUBLE PRECISION, PARAMETER :: rds = 180.0d0/pi         ! degree to radian conversion

  DOUBLE PRECISION, PARAMETER :: zero  = 0.0d0
  DOUBLE PRECISION, PARAMETER :: half  = 0.5d0
  DOUBLE PRECISION, PARAMETER :: one   = 1.0d0
  DOUBLE PRECISION, PARAMETER :: two   = 2.0d0
  DOUBLE PRECISION, PARAMETER :: three = 3.0d0
  DOUBLE PRECISION, PARAMETER :: four  = 4.0d0
  DOUBLE PRECISION, PARAMETER :: five  = 5.0d0
  DOUBLE PRECISION, PARAMETER :: six   = 6.0d0
  DOUBLE PRECISION, PARAMETER :: seven = 7.0d0
  DOUBLE PRECISION, PARAMETER :: eight = 8.0d0
  DOUBLE PRECISION, PARAMETER :: nine  = 9.0d0
  DOUBLE PRECISION, PARAMETER :: ten   = 10.0d0


END MODULE constants
