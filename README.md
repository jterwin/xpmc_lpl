# Exoplanet Carona documentation


## Programs
There are two different executables
 - Single core program ::xpmc
 - Multicore program ::xpmc_mpi


## Current Results

Here is a summary of the current results.

### Basics

To visualize the results. Here is an images of the number density in
the orbital plane, which I call the xy plane, with the axis scaled to
the the planet radius rp. The dotted line is the orbital path, the oribital
direction is consistent with the right hand rule, and the star is
locate at x=-73.6 rp.
![number density in xy plane](docs/images/plrtg_nxy.png)

Here are some plots relevant to the photo-ionization rates: the
average column depth, the average flux, the ionization lifetime, and
the probabilty an atom will be ionized in a timestep. 
![photo ionization with shielding](docs/images/ionization.png)

It is often more convenient to look at the column density as opposed
to the local density because the resolution as better and the
numerical noise is less. The caviat is, of course, that these are not
exactly simulated observations. Here is a look down in the xy plane,
again the dotted line is the orbital path.
![column density in xy plane](docs/images/plxyz_colnxy.png)

And here is the column density in the yz plane. Here the dotted line
is the outline of the star, and the orbital direction is to the right.
![column density in yz plane](docs/images/plxyz_colnyz.png)



### Solar transit

I tabulate the column densities on a grid containing the solar disc. To capture different times during the transit,
the particles arount the sun, defined by a range of theta (related to time during transit) and inclination.

#### using coln

The resulting column densities look like:

![column density in yz plane for different transit times](docs/images/startran_coln.png)

I can take these column densities and simulate what a transit looks
like. For now I use a single value of sigma=2.0*10^{-23} m^2, until I
make use of the velocity tabulations directly:

![animation of transit, using column densities](docs/images/trans_anim.gif)

Making a sum over these images, I can compute an estimated transit
profile:

![transit animation](docs/images/trans_vs_time.png)


#### using colnv

I tabulate the column densities versus position and velocity. This can
then be used to compute cross section as a function of velocity. To
start, I compute this in the staryz view, and compute the optical
depth as a function of position.

![Optical depth using the velocity column densities](docs/images/staryz_colnv_tau.png)
