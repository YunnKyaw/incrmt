#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sys/types.h>
#include <sys/stat.h>
#include <vector>

#include "common.hh"
#include "object.hh"
#include "obj_field.hh"
#include "fluid_2d.hh"

int main(int argc,char **argv) {

    // Check for at least one command-line argument.
    if(argc!=2) {
        fputs("Syntax: ./bdry_example <n>\n",stderr);
        return 1;
    }

    // Some default settings
    int m=atoi(argv[1]);
    if(m<2||m>65536) {
        fputs("Grid resolution out of range\n",stderr);
        return 1;
    }
    double T=4;                  // Simulation duration
    int num_frames=200;          // Number of output frames
    double tw=2.5;               // Transition width (in grid spacings)
    double pinw=2.5;             // Pinning width (in grid spacings)
    int ntrace=512;              // Number of tracers
    bool set_velocity=true;      // Whether solids initialize their own velocity, or
                                 // inherit the fluid's velocity
    bool solid_prd_bc=false;     // Whether to apply periodic boundary conditions to
                                 // the reference map fields

    // File output flags
    // 1 - u                128 - solid Y
    // 2 - v                256 - solid phi
    // 4 - speed            512 - only subregions for solids
    // 8 - pressure         1024 - add ghost regions
    // 16 - vorticity       2048 - difference fields
    // 32 - density         4096 - divergence
    // 64 - solid X         8192 - parsable timing information
    unsigned int fflags=8|16|64|128|256|512;

    // Default fluid/solid parameters
    double rhof=1;            // Fluid density
    double rhos=1;            // Solid density
    double visc=1e-3;         // Fluid viscosity
    double G=24;              // Shear modulus

    // Specify padding factors for extra viscosity and timestep
    double ev_mult=0.8;       // The multiplier to apply to the extra viscosity
    double ev_trans_mult=1;   // The multiplier to apply to the additional
                              // extra viscosity term in the transition region
    double dt_pad=0.4;        // The padding to apply to the timestep restriction
                              // due to physical terms
    double dt_ev_pad=0.8;     // The padding to apply to the timestep restriction
                              // due to the extra viscosity

    // Set up different simulation examples
    sim_type *sim_t=NULL;
    std::vector<object*> obj;

    // Open output filename
    const char fa[]="bd_ex3",fname[]="bd_ex3.odr";
    mkdir(fname,S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);

    // Set grid resolution and various simulation constants
    G=48;visc=1e-2;rhos=3;
    T=4*M_PI;

    // Create object and set non-periodic boundary conditions
    obj.push_back(new obj_simple_spin(0.8,0.5,0.125,0.2,M_PI,1,fa));

    // Create default simulation type if none has been set up
    const double ax=-1.5,bx=1.5,ay=-1.5,by=1.5;
    if(sim_t==NULL) sim_t=new sim_type(ax,bx,ay,by,false,false);

    // Construct the simulation class and add objects
    int n=m;
    printf("%d %d\n",m,n);
    fluid_2d f2d(m,n,*sim_t,visc,rhof,tw,pinw,ntrace,fflags,fname);
    f2d.solid_prd_bc=solid_prd_bc;
    mat_const mc(G,rhos,ev_trans_mult,set_velocity);
    for(unsigned int k=0;k<obj.size();k++) f2d.add_object(obj[k],mc);

    // Initialize rigid objects
    f2d.init_rigid_objects();
    double rx=-1,sx=-0.65,ry=-1.5,sy=-0.65;
    double ilx=1./(bx-ax),ily=1./(by-ay);
    int ilo=m*(rx-ax)*ilx,ihi=m*(sx-ax)*ilx;
    int jlo=n*(ry-ay)*ily,jhi=n*(sy-ay)*ily;
    bool *rp=f2d.rigid;
    printf("%d %d %d %d\n",jlo,jhi,ilo,ihi);
    for(int j=jlo;j<jhi;j++) for(int i=ilo;i<ihi;i++) rp[i+m*j]=true;

    // Initialize the simulation and set the extra viscosity and timestep based
    // on the padding factors
    f2d.initialize(ev_mult,dt_pad,dt_ev_pad);

    // Run the simulation
    f2d.solve(T,num_frames);

    // Free dynamically allocated objects
    delete sim_t;
    for(unsigned int k=0;k<obj.size();k++) delete obj[k];
}
