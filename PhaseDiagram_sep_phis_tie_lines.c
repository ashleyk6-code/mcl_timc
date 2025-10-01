#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define IM1 2147483563
#define IM2 2147483399
#define AM (1.0/IM1)
#define IMM1 (IM1-1)
#define IA1 40014
#define IA2 40692
#define IQ1 53668
#define IQ2 52774
#define IR1 12211
#define IR2 3791
#define NTAB 32
#define EPS 1.2e-7
#define RNMX (1.0-EPS)
#define NDIV (1+IMM1/NTAB)


float ran1(long *idum);
float gasdev(long *idum);
long initRan();
long double TM(long double *psiT, long double *psi, long double *M, int N, int dim);

float ran1(long *idum)
{
	int j;
	long k;
	static long idum2 = 123456789;
	static long iy=0;
	static long iv[NTAB];
	float temp;
	
	if(*idum <= 0)
	{
		if (-(*idum) < 1) *idum=1;
		else *idum = -(*idum);
		idum2 = (*idum);
		for(j=NTAB+7;j>=0;--j)
		{
			k=(*idum)/IQ1;
			*idum=IA1*(*idum-k*IQ1)-k*IR1;
			if(*idum<0) *idum+=IM1;
			if(j<NTAB) iv[j] = *idum;
		}
		iy = iv[0];
	}
	k = (*idum)/IQ1;
	*idum=IA1*(*idum-k*IQ1)-k*IR1;
	if(*idum<0) *idum += IM1;
	k=idum2/IQ2;
	if(*idum<0) idum2+= IM2;
	j=iy/NDIV;
	iy=iv[j]-idum2;
	iv[j] = *idum;
	if(iy<1) iy += IMM1;
	if((temp=AM*iy) > RNMX) return RNMX;
	else return temp;
}

float gasdev(long *idum)
{
	float ran1(long *idum);
	static int iset=0;
	static float gset;
	float fac,rsq,v1,v2;
	
	if (*idum < 0) iset = 0;
	if (iset == 0)
	{
		do
		{
			v1 = 2.0*ran1(idum)-1.0;
			v2 = 2.0*ran1(idum)-1.0;
			rsq = v1*v1+v2*v2;
		}
		while(rsq >= 1.0 || rsq == 0.0);
		fac=sqrt(-2.0*log(rsq)/rsq);
		gset=v1*fac;
		iset=1;
		return v2*fac;
	}
	else
	{
		iset = 0;
		return gset;
	}
}

long initRan() {
    time_t seconds;
    time(&seconds); //switched from time due to crashes... unsure why...
    return -1*(unsigned long)(seconds); //Dividing by 100 keeps within correct bounds? not sure why this works
}

#include "MultFunc.h"

int main (int argc, const char * argv[])
{

	char *output = malloc(sizeof(char)*300);

	int Np, Nn, tmax, i, j, k, l, m, t, b, z;
	int count, num;
	int r, q;
	int dim = 5;
	int counter4 = 0;

	long double eps_1[6] = {0.001, 0.005, 0.01, 0.025, 0.05, 0.1};
	long double lengths[7] = {0, 2, 4, 6, 8, 10, 12};
	long double charge_density[7] = {.95, .9, .8, .7, .6, .5, .4};
	long double counter;
	long double Ao, Bo, Ap, An, Bp, Bn, phiPpa, phiPna, phiSpa, phiSna, phiWa, phiPpan, phiPnan, phiSpan, phiSnan, phiWan;
	long double zeta, Xip, Xin, Fa, Ftot0, Ftot1;
	long double phiPa_ave, phiSa_ave;
	long double frac_end_n, frac_end_p;
	long double Gamma_1, gamma_0;
	long double TMn_ave, TMp_ave, H, lambda;
	long double chi = 0.7;

	float random;
	
	long double *Mp = calloc(25, sizeof(long double));
	long double *Mn = calloc(25, sizeof(long double));
	long double *psiT = calloc(5, sizeof(long double));
	long double *psin = calloc(5, sizeof(long double));
	long double *psip = calloc(5, sizeof(long double));
	long double *psi_tempa = calloc(dim, sizeof(long double));

	FILE *inputfile;
	inputfile = fopen("tie_lines_grid.txt", "r");
	while (!feof(inputfile))
	{
		fscanf(inputfile, "%LF\t%LF\t%LF\t%LF\t%LF\n", &phiPpan, &phiPnan, &phiSpan, &phiSnan, &phiWan);
		counter4 += 1;
	}
	fclose(inputfile);
	long double *phiPpas = calloc(counter4, sizeof(long double));
	long double *phiPnas = calloc(counter4, sizeof(long double));
	long double *phiSpas = calloc(counter4, sizeof(long double));
	long double *phiSnas = calloc(counter4, sizeof(long double));
	long double *phiWas = calloc(counter4, sizeof(long double));

	counter4 = 0;
	inputfile = fopen("tie_lines_grid.txt", "r");
	while (!feof(inputfile))
	{
		fscanf(inputfile, "%LF\t%LF\t%LF\t%LF\t%LF\n", &phiPpan, &phiPnan, &phiSpan, &phiSnan, &phiWan);
		phiPpas[counter4] = phiPpan;
		phiPnas[counter4] = phiPnan;
		phiSpas[counter4] = phiSpan;
		phiSnas[counter4] = phiSnan;
		phiWas[counter4] = phiWan;
		counter4 += 1;
	}
	fclose(inputfile);
	time_t theTime;
	time(&theTime);
	
	long *idum = malloc(sizeof(long));
	*idum = initRan();
	
	// ntota = 2000000;
	// ntotb = 2000000;
	FILE *outputfile;
	
	gamma_0 = expl(-0.7/2.0);
	Gamma_1 = expl(-0.7/(2.0*sqrtl(2.0)));
	zeta = 15.0;
	Ao = 15.5;
	Bo = 12.2;
	Nn = 30;
	Np = 100;

	if (Nn < Np)
	{
		frac_end_p = ((long double)Nn - 2)/(long double)Nn;
		frac_end_n = 1.0;
	}

	if (Nn > Np)
	{
		frac_end_n = ((long double)Np - 2)/(long double)Np;
		frac_end_p = 1.0;
	}
	if (Nn == Np)
	{
		frac_end_n = 1.0;
		frac_end_p = 1.0;
	}

	sprintf(output, "Sep_phis_tie_line_all.txt");
	outputfile = fopen(output, "w");
	fprintf(outputfile, "PhiPa_ave\tPhiSa_ave\tFa\n");
	fclose(outputfile);
	for (num = 0; num < counter4; ++num)
	{
		printf("%d\t%d\n", num, counter4);

		phiPpa = phiPpas[num];
		phiPna = phiPnas[num];
		phiSpa = phiSpas[num];
		phiSna = phiSnas[num];
		phiWa = phiWas[num];
		
		Np = 100;
		Nn = 100;

		Ap = Ao*phiSpa; An = Ao*phiSna;
		Bp = Bo*phiPpa; Bn = Bo*phiPna;
		
		Ap = Ao*phiSpa; An = Ao*phiSna;
		Bp = Bo*phiPpa; Bn = Bo*phiPna;
			
	#include "DefineMatrix_diff_bw_multiple.h"
			
		Xip = TM(psiT, psip, Mp, Np, dim);
		Xin = TM(psiT, psin, Mn, Nn, dim);

		Fa = phiWa*logl(phiWa) - 0.5*phiPpa*logl(Xip)/(long double)Np - 0.5*phiPna*logl(Xin)/(long double)Nn + zeta*powl(0.8*(phiPpa+phiPna)+phiSpa+phiSna,3.0) + 100.0*(phiPpa+phiSpa-phiPna-phiSna)*(phiPpa+phiSpa-phiPna-phiSna) + chi*phiWa*(phiPpa + phiPna);
		
		if(phiSpa > 0.0){ Fa += phiSpa*logl(phiSpa);}
		if(phiSna > 0.0){ Fa += phiSna*logl(phiSna);}
		if(phiPpa > 0.0){ Fa += phiPpa*logl(phiPpa)/(long double)Np;}
		if(phiPna > 0.0){ Fa += phiPna*logl(phiPna)/(long double)Nn;}

		phiPa_ave = phiPpa + phiPna;
		phiSa_ave = phiSpa + phiSna;

		outputfile = fopen(output, "a");
		fprintf(outputfile, "%LF\t%LF\t%LF\n", phiPa_ave, phiSa_ave, Fa);
		fclose(outputfile);
	}	       
	return 0;
}
