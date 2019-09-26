#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../allvars.h"
#include "../proto.h"
#include "./cooling.h"

#ifdef COOL_GRACKLE
#include <grackle.h>
#define ENDRUNVAL 91234

//
// 'mode' -- tells the routine what to do
//
//     0 == solve chemistry and assign new abundances
//     1 == calculate and return cooling time
//     2 == calculate and return temperature
//     3 == calculate and return pressure
//     4 == calculate and return gamma (only valid when COOL_GRACKLE_CHEMISTRY>0)
//
double CallGrackle(double u_old, double rho, double dt, double ne_guess, int target, int mode)
{
    gr_float returnval = 0.0;

    int field_size = 1;

    All.GrackleUnits.a_value = All.cf_atime;

    All.GrackleFieldData.grid_rank = 3;
    All.GrackleFieldData.grid_dimension = malloc(3*sizeof(int));
    All.GrackleFieldData.grid_start = malloc(3*sizeof(int));
    All.GrackleFieldData.grid_end = malloc(3*sizeof(int));
    int i;
    for (i = 0;i < 3;i++) {
        All.GrackleFieldData.grid_dimension[i] = 1; // the active dimension not including ghost zones.
        All.GrackleFieldData.grid_start[i]     = 0;
        All.GrackleFieldData.grid_end[i]       = 0;
    }
    All.GrackleFieldData.grid_dimension[0] = field_size;
    All.GrackleFieldData.grid_end[0]       = field_size - 1;

    All.GrackleFieldData.x_velocity = malloc(sizeof(gr_float));
    All.GrackleFieldData.y_velocity = malloc(sizeof(gr_float));
    All.GrackleFieldData.z_velocity = malloc(sizeof(gr_float));
    All.GrackleFieldData.density = malloc(sizeof(gr_float));
    All.GrackleFieldData.internal_energy = malloc(sizeof(gr_float));
    All.GrackleFieldData.metal_density = malloc(sizeof(gr_float));

    *All.GrackleFieldData.x_velocity          = SphP[target].VelPred[0];
    *All.GrackleFieldData.y_velocity          = SphP[target].VelPred[1];
    *All.GrackleFieldData.z_velocity          = SphP[target].VelPred[2];
    *All.GrackleFieldData.density             = rho;
    *All.GrackleFieldData.internal_energy     = u_old;

#ifdef METALS
    *All.GrackleFieldData.metal_density = *All.GrackleFieldData.density * P[target].Metallicity[0];
#else
    *All.GrackleFieldData.metal_density = *All.GrackleFieldData.density * 0.02;
#endif

    gr_float tiny = 1.0e-20;

#if (COOL_GRACKLE_CHEMISTRY >= 1) // non-tabular
    // Atomic

    All.GrackleFieldData.e_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HI_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HII_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HM_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HeI_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HeII_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HeIII_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.H2I_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.H2II_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.DI_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.DII_density = malloc(sizeof(gr_float));
    All.GrackleFieldData.HDI_density = malloc(sizeof(gr_float));


    *All.GrackleFieldData.e_density    = *All.GrackleFieldData.density * ne_guess;

    *All.GrackleFieldData.HI_density    = *All.GrackleFieldData.density * SphP[target].grHI;  //initialized with HYDROGEN_MASSFRAC
    *All.GrackleFieldData.HII_density   = *All.GrackleFieldData.density * SphP[target].grHII;
    *All.GrackleFieldData.HM_density    = *All.GrackleFieldData.density * SphP[target].grHM;

    *All.GrackleFieldData.HeI_density   = *All.GrackleFieldData.density * SphP[target].grHeI;
    *All.GrackleFieldData.HeII_density  = *All.GrackleFieldData.density * SphP[target].grHeII;
    *All.GrackleFieldData.HeIII_density = *All.GrackleFieldData.density * SphP[target].grHeIII;

    *All.GrackleFieldData.H2I_density  = *All.GrackleFieldData.density * tiny;
    *All.GrackleFieldData.H2II_density = *All.GrackleFieldData.density * tiny;
    *All.GrackleFieldData.DI_density   = *All.GrackleFieldData.density * tiny;
    *All.GrackleFieldData.DII_density  = *All.GrackleFieldData.density * tiny;
    *All.GrackleFieldData.HDI_density  = *All.GrackleFieldData.density * tiny;

#if (COOL_GRACKLE_CHEMISTRY >= 2) // Atomic+(H2+H2I+H2II)
    *All.GrackleFieldData.H2I_density  = *All.GrackleFieldData.density * SphP[target].grH2I;
    *All.GrackleFieldData.H2II_density = *All.GrackleFieldData.density * SphP[target].grH2II;
#endif

#if (COOL_GRACKLE_CHEMISTRY >= 3) // Atomic+(H2+H2I+H2II)+(DI+DII+HD)
    *All.GrackleFieldData.DI_density   = *All.GrackleFieldData.density * SphP[target].grDI;
    *All.GrackleFieldData.DII_density  = *All.GrackleFieldData.density * SphP[target].grDII;
    *All.GrackleFieldData.HDI_density  = *All.GrackleFieldData.density * SphP[target].grHDI;
#endif

// UNDEFINED MEMBERS OF THE STRUCT (USEFUL ONLY FOR UNUSED FLAGS) ///////////////////////////////////////////////////////////////////////////////

/*
  gr_float grid_dx;

  gr_float *volumetric_heating_rate;
  gr_float *specific_heating_rate;

  gr_float *RT_heating_rate;
  gr_float *RT_HI_ionization_rate;
  gr_float *RT_HeI_ionization_rate;
  gr_float *RT_HeII_ionization_rate;
  gr_float *RT_H2_dissociation_rate;

  gr_float *H2_self_shielding_length;
*/
    
#endif // COOL_GRACKLE_CHEMISTRY

    switch(mode) {
        case 0:  //solve chemistry & update values
	    if(solve_chemistry(&All.GrackleUnits,
				&All.GrackleFieldData,
				dt) == 0)	{
		fprintf(stderr, "Error in solve_chemistry.\n");
                endrun(ENDRUNVAL);
            }

	     // Assign variables back
#if (COOL_GRACKLE_CHEMISTRY >= 1) // Atomic
            SphP[target].grHI    = *All.GrackleFieldData.HI_density    / *All.GrackleFieldData.density;
            SphP[target].grHII   = *All.GrackleFieldData.HII_density   / *All.GrackleFieldData.density;
            SphP[target].grHM    = *All.GrackleFieldData.HM_density    / *All.GrackleFieldData.density;
            
            SphP[target].grHeI   = *All.GrackleFieldData.HeI_density   / *All.GrackleFieldData.density;
            SphP[target].grHeII  = *All.GrackleFieldData.HeII_density  / *All.GrackleFieldData.density;
            SphP[target].grHeIII = *All.GrackleFieldData.HeIII_density / *All.GrackleFieldData.density;
            
#if (COOL_GRACKLE_CHEMISTRY >= 2) // Atomic+(H2+H2I+H2II)
            SphP[target].grH2I   = *All.GrackleFieldData.H2I_density   / *All.GrackleFieldData.density;
            SphP[target].grH2II  = *All.GrackleFieldData.H2II_density  / *All.GrackleFieldData.density;
#endif
            
#if (COOL_GRACKLE_CHEMISTRY >= 3) // Atomic+(H2+H2I+H2II)+(DI+DII+HD)
            SphP[target].grDI    = *All.GrackleFieldData.DI_density    / *All.GrackleFieldData.density;
            SphP[target].grDII   = *All.GrackleFieldData.DII_density   / *All.GrackleFieldData.density;
            SphP[target].grHDI   = *All.GrackleFieldData.HDI_density   / *All.GrackleFieldData.density;
#endif
#endif
            returnval = *All.GrackleFieldData.internal_energy;
            break;
            
        case 1:  //cooling time
	    {
		gr_float cooling_time;
		if(calculate_cooling_time(&All.GrackleUnits,
					&All.GrackleFieldData,
                                      	&cooling_time) == 0) {
                	fprintf(stderr, "Error in calculate_cooling_time.\n");
                	endrun(ENDRUNVAL);
            	}
            	returnval = cooling_time;
            	break;
	    }
        case 2:  //calculate temperature
	    {
	    	gr_float temperature;
            	if(calculate_temperature(&All.GrackleUnits,
				    	&All.GrackleFieldData,
					&temperature) == 0) {
                	fprintf(stderr, "Error in calculate_temperature.\n");
                	endrun(ENDRUNVAL);
            	}
            	returnval = temperature;
            	break;
	    }
        case 3:  //calculate pressure
	    {
	    gr_float pressure;
            if(calculate_pressure(&All.GrackleUnits,
				&All.GrackleFieldData,
				&pressure) == 0) {
                	fprintf(stderr, "Error in calculate_pressure.\n");
                	endrun(ENDRUNVAL);
            	}
            	returnval = pressure;
            	break;
	    }
        case 4:  //calculate gamma
	    {
		gr_float gamma;
            	if(calculate_gamma(&All.GrackleUnits,
				&All.GrackleFieldData,
				&gamma) == 0) {
                	fprintf(stderr, "Error in calculate_gamma.\n");
                	endrun(ENDRUNVAL);
            	}
            	returnval = gamma;
            	break;
	    }
    } //end switch

    return returnval;
}




//Initialize Grackle
void InitGrackle(void)
{
    grackle_verbose = 0;
    // Enable output
    if(ThisTask == 0) grackle_verbose = 1;
    
    // First, set up the units system.
    // These are conversions from code units to cgs.
    All.GrackleUnits.comoving_coordinates = 0; //All.ComovingIntegrationOn; // 1 if cosmological sim, 0 if not
    All.GrackleUnits.density_units        = All.UnitDensity_in_cgs * All.HubbleParam * All.HubbleParam;
    All.GrackleUnits.length_units         = All.UnitLength_in_cm / All.HubbleParam;
    All.GrackleUnits.time_units           = All.UnitTime_in_s / All.HubbleParam;
    All.GrackleUnits.velocity_units       = All.UnitVelocity_in_cm_per_s;
    All.GrackleUnits.a_units              = 1.0; // units for the expansion factor
    
    // Second, create a chemistry object for parameters and rate data.
    chemistry_data *my_grackle_data;
    my_grackle_data = malloc(sizeof(chemistry_data));
    if (set_default_chemistry_parameters(my_grackle_data) == 0) {
        fprintf(stderr, "Error in set_default_chemistry_parameters.\n");
        exit(ENDRUNVAL);
    }
    // Third, set parameter values for chemistry & cooling
    
    /* optional flags:: */
    
    // Flag to control which three-body H2 formation rate is used.
    //    0: Abel, Bryan & Norman (2002),
    //    1: Palla, Salpeter & Stahler (1983),
    //    2: Cohen & Westberg (1983),
    //    3: Flower & Harris (2007),
    //    4: Glover (2008).
    //    These are discussed in Turk et. al. (2011). Default: 0.
    my_grackle_data->three_body_rate        = 0;
    
#ifdef METALS
    // Flag to enable metal cooling using the Cloudy tables. If enabled, the cooling table to be used must be specified with the grackle_data_file parameter. Default: 0.
    my_grackle_data->metal_cooling          = 1;                   // metal cooling on
    // Flag to enable H2 formation on dust grains, dust cooling, and dust-gas heat transfer follow Omukai (2000). This assumes that the dust to gas ratio scales with the metallicity. Default: 0.
    my_grackle_data->h2_on_dust             = 0;                   // dust cooling/chemistry on
    // Flag to enable a spatially uniform heating term approximating photo-electric heating from dust from Tasker & Bryan (2008). Default: 0.
    // If photoelectric_heating enabled, photoelectric_heating_rate is the heating rate in units of erg cm-3 s-1. Default: 8.5e-26.
    //   (Caution: this tends to heat gas even at extremely high densities to ~3000 K, when it should be entirely self-shielding)
    my_grackle_data->photoelectric_heating            = 1;         // photo-electric on [but not adjusted to local background, beware!]
    my_grackle_data->photoelectric_heating_rate       = 8.5e-26;
#else
    my_grackle_data->metal_cooling          = 0;                   // metal cooling on
    my_grackle_data->h2_on_dust             = 0;                   // dust cooling/chemistry off
    my_grackle_data->photoelectric_heating            = 0;
    my_grackle_data->photoelectric_heating_rate       = 8.5e-26;
#endif
    
    // Flag to enable an effective CMB temperature floor. This is implemented by subtracting the value of the cooling rate at TCMB from the total cooling rate. Default: 1.
    my_grackle_data->cmb_temperature_floor  = 1;
    // Flag to enable a UV background. If enabled, the cooling table to be used must be specified with the grackle_data_file parameter. Default: 0.
    my_grackle_data->UVbackground           = 1;                  // UV background on
    // Flag to enable Compton heating from an X-ray background following Madau & Efstathiou (1999). Default: 0.
    my_grackle_data->Compton_xray_heating   = 1;
    
    
    // Flag to enable H2 collision-induced emission cooling from Ripamonti & Abel (2004). Default: 0.
    my_grackle_data->cie_cooling                      = 0;
    // Flag to enable H2 cooling attenuation from Ripamonti & Abel (2004). Default: 0
    my_grackle_data->h2_optical_depth_approximation   = 0;
    
    // Intensity of a constant Lyman-Werner H2 photo-dissociating radiation field,
    //    in units of 10-21 erg s-1 cm-2 Hz-1 sr-1. Default: 0.
    my_grackle_data->LWbackground_intensity           = 0;
    // Flag to enable suppression of Lyman-Werner flux due to Lyman-series absorption
    //    (giving a sawtooth pattern), taken from Haiman & Abel, & Rees (2000). Default: 0.
    my_grackle_data->LWbackground_sawtooth_suppression = 0;


    /* added flags ///////////////////////////////////////////////////////////////////////////////////////// */
    my_grackle_data->use_radiative_transfer = 0;
    // For both UV bkgd and RT; options for length scale:
    //     1: Sobolev-like (from WG11)
    //     2: array of lengths
    //     3: local Jeans length
    // Default: 0.
    my_grackle_data->H2_self_shielding = 0;
    // Flag for self-shielding from UV bkgd. Default: 0.
    my_grackle_data->self_shielding_method = 0;


    /* fixed flags:: */
    
    // Flag to activate the grackle machinery:
    my_grackle_data->use_grackle            = 1;                   // grackle on (duh)
    // Path to the data file containing the metal cooling and UV background tables:
    my_grackle_data->grackle_data_file      = All.GrackleDataFile; // data file
    // Flag to include radiative cooling and actually update the thermal energy during the
    // chemistry solver. If off, the chemistry species will still be updated. The most
    // common reason to set this to off is to iterate the chemistry network to an equilibrium state. Default: 1.
    my_grackle_data->with_radiative_cooling = 1;                   // cooling on
    // The ratio of specific heats for an ideal gas. A direct calculation for the molecular component is used if primordial_chemistry > 1. Default: 5/3.
    my_grackle_data->Gamma                  = GAMMA;              // our eos set in Config.sh
    // Flag to control which primordial chemistry network is used (set by Config file)
#ifndef COOL_GRACKLE_CHEMISTRY
    my_grackle_data->primordial_chemistry = 0;                     // fully tabulated cooling
#else
    my_grackle_data->primordial_chemistry = COOL_GRACKLE_CHEMISTRY;
#endif
    
    // Set initial expansion factor (for internal units).
    // Set expansion factor to 1 for non-cosmological simulation.
    double a_value = 1.0;
    if(All.ComovingIntegrationOn) a_value = All.TimeBegin;
    // Grackle3: a_value is in the struct
    All.GrackleUnits.a_value = a_value;

    
    // Finally, initialize the chemistry object.
    if (initialize_chemistry_data(&All.GrackleUnits) == 0) {
        fprintf(stderr, "Error in initialize_chemistry_data.\n");
        exit(ENDRUNVAL);
    }
    
    if(ThisTask == 0)
        printf("Grackle Initialized\n");
}

#endif  //COOL_GRACKLE
