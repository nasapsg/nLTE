#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <math.h>

#define PI 3.14159265
#define KE 6.9503568e-1         // Energy constant [k/hc = cm-1/K]
#define CS 2.99792458e8         // Speed of light [m/s]
#define HP 6.62606896e-34       // Planck's constant [J s]
#define RMAX  100
#define NLEV  180000
#define NSOLAR 10000000
#define NSOLARUV 4000

int main(int argc, char *argv[])
{
  char molecule[10] = "co";
  double Tmin = 5.0, Tmax = 5.0;
  double hmin = 0.0, hmax = 0.0;
  double fmin = 1000.0;
  double fmax = 50000.0;
  double gmin = 1e-12;
  double rh = 1.00;
  double xiso = 1.00;
  int wrot = 0;
  char odir[50] = "../../data";

  // Extract parameters from the command line
  if (argc>1)  strcpy(molecule,argv[1]);
  if (argc>2)  sscanf(argv[2], "%lf", &Tmin);
  if (argc>3)  sscanf(argv[3], "%lf", &Tmax);
  if (argc>4)  sscanf(argv[4], "%lf", &hmin);
  if (argc>5)  sscanf(argv[5], "%lf", &hmax);
  if (argc>6)  sscanf(argv[6], "%lf", &fmin);
  if (argc>7)  sscanf(argv[7], "%lf", &fmax);
  if (argc>8)  sscanf(argv[8], "%le", &gmin);
  if (argc>9)  sscanf(argv[9], "%le", &rh);
  if (argc>10) sscanf(argv[10],"%le", &xiso);
  if (gmin<=0) wrot=1;

  // See if non-LTE populations are available
  char line[1000], file[200];
  double pops[2][100]; int npop=0;
  sprintf(file, "pops/%s_%.2f.txt", molecule, rh);
  FILE *fr = fopen(file, "r");
  if (fr!=NULL) {
    while(fgets(line, 1000, fr) != NULL)  {
      sscanf(line, "%lf %*d %lf", &pops[0][npop], &pops[1][npop]);
      npop++;
    }
    fclose(fr);
    Tmax=Tmin;
  }

  // Define levels
  double El, Eu, wl, wu, Aul, flu, glu, gul, br, At, Qtot, Tr, Blu, Bul, Jv, Pl, hdelta, flus, gtot, es=1.0, Slu, lam;
  char vhs[10], rsc, sym[20]=""; long i,k,nlines=0,nlev=0,iu,il,spt,iter,ir,rmax=1,rlmax=0;
  double **levels = malloc(9*sizeof(double*));
  for (i=0;i<9;i++) levels[i] = malloc(NLEV*sizeof(double));
  long *irot = malloc(NLEV*sizeof(long));
  long *irs = malloc(RMAX*sizeof(long));
  double *gls[RMAX], *glc[RMAX];
  for (i=0;i<RMAX;i++) { gls[i] = malloc(NLEV*sizeof(double)); glc[i] = malloc(NLEV*sizeof(double)); }
  sprintf(file, "lists/%s.states", molecule);
  fr = fopen(file, "r"); Qtot=0.0;
  while(fgets(line, 1000, fr) != NULL)  {
   if (strcmp(molecule,"ch")==0) {
     sscanf(line, "%ld %lf %lf %*f %*f %*f %*s %s", &i, &El, &wl, sym);
     if (sym[0]=='X') es=1.0; else es=0.0; // Electronic weight
     El -= 14.276030;
   } else if (strcmp(molecule,"sio")==0) {
    sscanf(line, "%ld %lf %lf", &i, &El, &wl);
    sscanf(line+114, "%lf", &El);
   } else {
    sscanf(line, "%ld %lf %lf", &i, &El, &wl);
   }
   levels[0][i] = El;
   levels[1][i] = wl;
   levels[5][i] = es;
   levels[6][i] = 0.0;   
   if (es==0.0) continue;

   // Define non-LTE population
   for (k=0;k<npop;k++) if (fabs(El-pops[1][k])<1e-3) levels[6][i] = pops[0][k];
   Qtot += wl*es*exp(-El/(KE*100.0));

   // Define rotational ID
   if (El<1000 && rmax<RMAX && es>0.0) {
     irot[i] = rmax;
     irs[rmax] = i;
     rmax++;
   }
  }
  nlev = i;
  fclose(fr);

  // Read lines
  long NLINE = 6100000; // Most lines require at most this number of lines
  if (strcmp(molecule,"sio")==0) NLINE = 92000000; // SiO needs a large array
  double **lpar = malloc(4*sizeof(double*));
  for (i=0;i<4;i++) lpar[i] = malloc(NLINE*sizeof(double));
  int **lids = malloc(2*sizeof(int*));
  for (i=0;i<2;i++) lids[i] = malloc(NLINE*sizeof(int));
  sprintf(file, "lists/%s.trans", molecule);
  fr = fopen(file, "r"); i=0;
  while(fgets(line, 1000, fr) != NULL)  {
   sscanf(line, "%ld %ld %le %le", &iu, &il, &Aul, &flu);
   lids[0][i] = iu;
   lids[1][i] = il;
   lpar[0][i] = flu;
   lpar[1][i] = Aul;
   if (irot[iu]>0 && irot[il]>0) rlmax++;
   i++;
  }
  nlines = i;
  fclose(fr);

  // Read solar spectrum
  double static solar[2][NSOLAR];
  fr = fopen("solarspec.bin", "r");
  fread(solar, 2*NSOLAR, sizeof(double), fr);
  fclose(fr);
  double dsol = solar[0][1]-solar[0][0];

  // Read UV solar spectrum
  double static solarUV[2][NSOLARUV]; i=0;
  fr = fopen("solaruv.txt", "r");
  while(fgets(line, 1000, fr) != NULL)  {
   if (line[0]=='#') continue;
   sscanf(line, "%le %le", &lam, &Jv);
   Jv *= 6.807E-5;               // Convert from W/m2/um/sr to W/m2/um or J/s/m2/um
   Jv *= 1e-12*lam*lam/(CS*CS);  // Convert from J/s/m2/um to J s cm-3
   solarUV[0][i] = lam;
   solarUV[1][i] = Jv;
   i++;
  }
  fclose(fr);
  double dsolUV = solarUV[0][1] - solarUV[0][0];
  
  // Calculate fluorescence
  for (Tr=Tmin;Tr<=Tmax;Tr++) {
    // Calculate partition function
    for (i=1,Qtot=0.0;i<nlev;i++) Qtot += levels[1][i]*levels[5][i]*exp(-levels[0][i]/(KE*Tr)) / xiso;

    for (hdelta=hmin;hdelta<=hmax;hdelta++) {
      // Calculate pumps
      for (i=1;i<nlev;i++) { levels[2][i]=0.0; levels[4][i]=0.0; levels[8][i]=0.0; }
      for (k=0,gtot=0.0;k<nlines;k++) {
        flu = lpar[0][k];
        Aul = lpar[1][k];
        iu  = lids[0][k];
        il  = lids[1][k];
        El  = levels[0][il];
        Eu  = levels[0][iu];
        ir  = irot[il];
        wu  = levels[1][iu];
        wl  = levels[1][il];
        es  = levels[5][il];
        Pl  = levels[6][il];
        if (flu<1e-5) flu = Eu-El;
        if (flu<1e-5) continue;
        if (npop==0) Pl = es*wl*exp(-El/(KE*Tr))/Qtot; // Fractional population for LTE ground
        flus= flu/(1.0 - (hdelta*1000.0/CS));
        lpar[2][k] = 0.0; lpar[3][k] = 0.0;

        if (flu<3e4) {
          spt  = round((flus - solar[0][0])/dsol);   // Use quick interpolation for a regular grid
          if (spt>=NSOLAR) Jv=0.0; else Jv=solar[1][spt]; // Flux of the sun at 1AU [J s cm-3] - Solar Atlas
        } else {
          spt  = round(((1e4/flus) - solarUV[0][0])/dsolUV); // Use quick interpolation for a regular grid
          if (spt>=NSOLARUV) Jv=0.0; else Jv=solarUV[1][spt]; // Flux of the sun at 1AU [J s cm-3] - Solar Atlas
        }
        Bul  = Aul / (8.0*PI*HP*flu*flu*flu);      // Einstein-B from Upper to Lower coeff [J-1 s-2 cm3, Simekova et al. 2006]
        Blu  = 1.0 * wu / wl * Bul;                // Einstein-B from Lower to Upper coeff [J-1 s-2 cm3, Simekova et al. 2006]
        Slu  = Aul / (Qtot * 8.0*PI*CS*1e2*flu*flu) * wu*(exp(-El/(KE*Tr)) - exp(-(El+flu)/(KE*Tr))); // Line intensity [cm-1 / (molec cm-2)]

        // Add pump and Aul
        if (ir>0 && irot[iu]<=0 && wrot) glc[ir][iu] = Blu * Jv; // Pumping rate due to this rotational line
        glu = Pl * Blu * Jv;                       // Line pumping rate [s-1] (Crovisier et al. 1983, page 9, A3)
        levels[2][iu] += Aul;                      // Add Einstein for branching ratio calculation
        levels[4][iu] += glu;                      // Add total pump
        levels[8][iu] += Slu*glu/flu;              // Add weighted line intensity
        gtot += glu;
      }

      // Calculate cascades
      for (iter=0;iter<4;iter++) {
        for (i=1;i<nlev;i++) {
          if (levels[2][i]<=0) continue;
          levels[3][i] = levels[4][i]; levels[4][i] = 0.0;
          levels[7][i] = levels[8][i]; levels[8][i] = 0.0;
          for (ir=1; ir<rmax && wrot; ir++) {
            gls[ir][i] = glc[ir][i];
            if (irot[i]<=0) glc[ir][i] = 0.0;
          }
        }
        for (k=0,gtot=0.0;k<nlines;k++) {
          Aul = lpar[1][k];
          iu  = lids[0][k];
          il  = lids[1][k];
          El  = levels[0][il];
          At  = levels[2][iu];
          if (At<=0.0) br=0.0;
          else br = Aul/At;
          for (ir=1; ir<rmax && irot[iu]<=0 && wrot; ir++) glc[ir][il] += gls[ir][iu]*br;
          gul = br*levels[3][iu];
          levels[4][il] += gul;
          lpar[2][k]    += gul;
          gtot += gul;
          levels[8][il] += br*levels[7][iu];
          lpar[3][k]    += br*levels[7][iu];
        }
      }

      // Save file
      if (wrot>0) break;
      if (hdelta<0) sprintf(vhs, "m%.0f", -hdelta); else sprintf(vhs, "p%.0f", hdelta);
      if (npop>0) sprintf(file, "%s/%s/%s-%.2f-%s.dat", odir, molecule, molecule, rh, vhs);
      else if (Tmin==Tmax) sprintf(file, "%s/%s/%s-%s.dat", odir, molecule, molecule, vhs);
      else if (hmin==hmax) sprintf(file, "%s/%s/%s-%.0fK.dat", odir, molecule, molecule, Tr);
      else sprintf(file, "%s/%s/%s-%.0fK-%s.dat", odir, molecule, molecule, Tr, vhs);
      fr = fopen(file, "w");
      for (k=0,gtot=0.0;k<nlines;k++) {
        flu = lpar[0][k];
        gul = lpar[2][k];
        if (gul<gmin || flu<fmin || flu>fmax) continue;
        Slu = lpar[3][k]*flu/gul;
        il  = lids[1][k];
        El  = levels[0][il];
        rsc = 0;
        fwrite(&flu, 1, 8, fr);
        fwrite(&gul, 1, 8, fr);
        fwrite(&El,  1, 8, fr);
        fwrite(&Slu, 1, 8, fr);
        fwrite(&rsc, 1, 1, fr);
        //gtot += gul*flu*CS*1e2*HP*1e7;
        gtot += gul;
      }
      fclose(fr);
      printf("%s %e\n", file, gtot);
    }
  }

  // Save rotational parameters
  if (wrot>0) {
    sprintf(file, "../../rot/%s.rot", molecule);
    fr = fopen(file, "w");
    fprintf(fr,"# Line spectroscopy from ExoMol: https://www.exomol.com\n");
    fprintf(fr,"# List of levels: ID Energy[cm-1] Weight Symmetry\n");
    fprintf(fr,"# Levels: %ld\n", rmax-1);
    for (ir=1; ir<rmax; ir++) fprintf(fr,"%3ld %12.6lf %6.1lf 0\n", ir, levels[0][irs[ir]], levels[1][irs[ir]]);
    fprintf(fr,"# Einstein Aul: IDup IDlow Aul[s-1] Frequency[cm-1]\n");
    fprintf(fr,"# Lines: %ld\n", rlmax);
    for (i=0;i<nlines;i++) if (irot[lids[0][i]]>0 && irot[lids[1][i]]>0) fprintf(fr,"%3ld %3ld %12.4le %12.6lf\n", irot[lids[0][i]], irot[lids[1][i]], lpar[1][i], lpar[0][i]);
    fprintf(fr,"# Pumping rate Gul: IDup IDlow Gul[s-1]\n");
    for (ir=1, rlmax=0; ir<rmax; ir++) for (i=1; i<rmax; i++) if (glc[ir][irs[i]]>0 && ir!=i) rlmax++;
    fprintf(fr,"# Pumpings: %ld\n", rlmax);
    for (ir=1, rlmax=0; ir<rmax; ir++) for (i=1; i<rmax; i++) if (glc[ir][irs[i]]>0 && ir!=i) fprintf(fr,"%3ld %3ld %12.4le\n", ir, i, glc[ir][irs[i]]);
    fclose(fr);
  }

  return 0;
}
