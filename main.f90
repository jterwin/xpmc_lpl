PROGRAM xpmc_xyz


  USE constants_mks
  USE params
  USE alea, ONLY: init_alea
  USE fascis, ONLY: sim_particles
  USE domus, ONLY: init_domus, scale_results, write_results

  implicit none


  write(*,*) ""
  write(*,*) "init"
  CALL init_params()
  CALL init_alea()
  CALL init_domus()



  write(*,*) ""
  write(*,*) "sim-ing"
  CALL sim_particles



  write(*,*) ""
  write(*,*) "fixing" 
  CALL scale_results()
  CALL write_results()


END PROGRAM xpmc_xyz
