// 1D FDTD simulation in 
// free space using sinisoidal wave
// hitting and dielectric magnetic medium 

# include <math.h>
# include <stdlib.h>
# include <stdio.h>
# define KE 200 
int main ()
{
    float ex[KE] = {0} ,hy[KE] = {0};
    float ca[KE],cb[KE],cc[KE];
    int n,k,kc,ke,kstart,NSTEPS;
    float eps0,eps_r,epsilon;
    float mu0,mu_r,mu;
    float sigma;
    float c0,c,eaf,cmplx,R,Z0,Ztilde,T,SWR;
    float ddx,dt,t;
    float freq_in;
    float t0,spread,pulse,pi;
    FILE *fp;
    float ex_low_m1 = 0, ex_low_m2 = 0, ex_high_m1 = 0, ex_high_m2 = 0; 
    pi=3.14159265358979323846;
    eps0=8.854187817e-12;      // Vacuum permivituvity (F/m)
    mu0=4*pi*1e-7;             // Vacuum Permeability (H/m)
    mu_r=1;                    // Assuming the medium is non magnetic    
    c0=1/sqrt(mu0*eps0);       // Speed of light in vacuum
    Z0=sqrt(mu0/eps0);         // Vaccum impedance

    ddx = .01;                       /*Cell Size*/
    dt = ddx/(2*c0);                 /*Time Step*/
    kc = KE/2;
    t0 = 40.0;
    spread = 12;

    /* Initialize to free space */
    for ( int k=1; k <= KE; k++ )  /*Iteration from k=1 to k=2200*/
        { 
        ex[k] = 0.; 
        hy[k] = 0.;
        ca[k] = 1;
        cb[k] = .5;
        }

        printf( "Dielectric starts at --> ");
        scanf("%d", &kstart);
        printf( "Relative Permitivity --> ");
        scanf("%f", &eps_r);
        printf( "Conductivity --> ");
        scanf("%f", &sigma);
        eaf=(sigma*dt)/(2*eps0*eps_r);
        printf( "Input frequency (MHz)--> ");
        scanf("%f", &freq_in);
        freq_in = freq_in*1e6;
        epsilon=eps0*eps_r;            //Absolute Permitivity
        mu=mu0*mu_r;                   //Absolute Permeability
        cmplx=sigma/(epsilon*2*M_PI*freq_in);
        Ztilde=sqrt((mu/epsilon)/(sqrt(1+pow(cmplx,2)))); //Complex Impedance of Lossy Dielectric
        R=(Ztilde-Z0)/(Ztilde+Z0);                        //Reflection Coefficient
        T=(2*Ztilde)/(Ztilde+Z0);                         //Transmission Coefficient
        SWR=(1+R)/(1-R);                                  //Standing Wave Ratio
        c=1/sqrt(mu*epsilon);                             //Speed of Light in The Medium

        printf("Medium Start at                          %d \n", kstart);
        printf("Frequency (Hz)                           %8.0f \n", freq_in);
        printf("Conductivity (S/m)                       %6.10f \n", sigma);
        printf("Relative Permitivity (dimesionless)      %6.10f \n", eps_r);
        printf("Relative Permeability (dimesionless)     %6.10f \n", mu_r);
        printf("Vaccum Permitivity (F/m)                 %6.10e \n", eps0);
        printf("Vaccum Permeability (H/m)                %6.10e \n", mu0);
        printf("Permitivity (F/m)                        %6.10e \n", epsilon);
        printf("Permeability (H/m)                       %6.10e \n", mu);
        printf("Speed of Light in Vaccum (m/s)           %10.10e \n", c0);
        printf("Speed of Light in The Medium (m/s)       %10.10e \n", c);
        printf("Vaccum Impedance (Ohm)                   %6.10f \n", Z0);
        printf("Magnitude of Complex Impedance (Ohm)     %6.10f \n", Ztilde);
        printf("Reflection Coefficient (dimensionless)   %6.10f \n", R);
        printf("Transmission Coefficient (dimensionless) %6.10f \n", T);
        printf("Standing Wave Ratio (dimensionless)      %10.10f \n", SWR); 

        for ( k=kstart; k <= KE; k++ )  /*iteration form k=kstart(the cell which is dielectric medium exists start to appear)*/
        {
            ca[k] = (1 - eaf)/(1 + eaf); 
            cb[k] = (.5)/(eps_r*(1 + eaf));
        }  

        for ( k=1; k <= KE; k++ )
        { printf( "%2d %6.6f %6.6f\n",k,ca[k],cb[k]); }

        t = 0;
        NSTEPS = 1;

    /* Main part of the program */
    while ( NSTEPS > 0 ) {
        printf( "NSTEPS --> ");
        scanf("%d", &NSTEPS);
        printf("%d \n", NSTEPS);
        n= 0;
        for ( n=1; n <=NSTEPS ; n++)
        {
            t = t + 1; 
            /* Main FDTD Loop */
            /* Calculate the Ex field */
            for ( k=1; k < KE; k++ ) /* the iteration from k=1 till k=199 (k<KE)*/
            { ex[k] = ca[k]*ex[k] + cb[k]*( hy[k-1] - hy[k] ) ; }

            /* Put a pulse at the low end*/
            pulse = sin(2*pi*freq_in*dt*t);
            ex[1] = ex[1] + pulse;
            printf( "%5.1f %6.6f %6.6f\n",t,pulse,ex[1]);

            /* Absorbing Boundary Conditions in free space */
            ex[0] = ex_low_m2;
            ex_low_m2 = ex_low_m1;
            ex_low_m1 = ex[1];

            ex[KE-1] = ex_high_m2;
            ex_high_m2 = ex_high_m1;
            ex_high_m1 = ex[KE-2];

            /* Calculate the Hy field */
            for ( k=0; k < KE-1; k++ ) 
            { hy[k] = hy[k] + .5*( ex[k] - ex[k+1] ) ; } 
        }
            //End of the Main FDTD Loop

            /* At the end of the calculation, print out
            the Ex and Hy fields */

            for ( k=1; k <= KE; k++ )
            { printf( "%3d %6.6f %6.6f\n",k,ex[k],hy[k]); }
            
            /* Write the E field out to a file "Ex" */
            fp=fopen( "Ex","w");
            for ( k=1; k <= KE; k++)

            { fprintf( fp," %6.6f \n",ex[k]);}
            fclose(fp);

            /* Write the H field out to a file "Hy" */
            fp=fopen( "Hy","w");
            for ( k=1; k <= KE; k++ )
            { fprintf( fp," %6.6f \n",hy[k]); }
            fclose(fp);
            printf( "t = %5.0f\n",t);

    } 
    
    return 0;
}
            