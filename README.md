# Exoplanet Carona documentation


## Programs
There are two different executables
 - Single core program ::xpmc
 - Multicore program ::xpmc_mpi


## Current Results

Here is a summary of the current results.

### Basics

![number density in xy plane](docs/images/plrtg_nxy.png)

![photo ionization with shielding](ionization.png)

![column density in xy plane](plxyz_colnxy.png)

![column density in yz plane](plxyz_colnyz.png)



### Solar transit

I tabulate the column densities on a grid containing the solar disc. To capture different times during the transit,
the particles arount the sun, defined by a range of theta (related to time during transit) and inclination. The
resulting column densities look like:

![column density in yz plane for different transit times](startran_coln.png)

I can take these column densities and simulate what a transit looks
like. For now I use a single value of sigma=2.0*10^-23 m^2, until I
make use of the velocity tabulations directly:

![animation of transit, using column densities](trans_anim.gif)

Making a sum over these images, I can compute an estimated transit
profile:

![transit animation](trans_vs_time.png)

