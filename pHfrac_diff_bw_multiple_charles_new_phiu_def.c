#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "MultFunc.h"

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


void cholesky(double *mm, int Chainlength, double *cc, int t)
{
	int n = Chainlength*3;
	int i,j,k,error;
	double sum;
    error = 0;
	for(i = 0; i<n; ++i)
	{
		for(j = 0; j<n; ++j)
		{
			cc[i+n*j] = 0;
		}
	}
	for(i=0; i<n;++i)
	{
		for(j=i;j<n;++j)
		{
			sum = mm[i+n*j];
			for(k=i-1; k>=0;--k)
			{
				sum -= cc[k+n*i]*cc[k+n*j];
			}
			if(i==j)
			{
				if(sum<=0)
				{
	//				printf("%d, %d, %d, %f\n", t, i,j,sum);
                    error = 1;
				}
				cc[i+n*i]=sqrt(sum);
			}
			else
			{
				if(cc[i+n*i] == 0)
				{
                    error = 1;
				}
				else
				{
					cc[i+n*j] = sum/cc[i+n*i];
				}
			}
		}
	}
    if(error == 1)
    {
        printf("%d\n", t);
        for(i = 0; i<n; ++i)
        {
            for(j = 0; j<n; ++j)
            {
                cc[i+n*j] = 0.0;
                if(i==j) cc[i+n*j] = 1.0;
            }
        }
    }
}
long initRan() {
    time_t seconds;
    time(&seconds); //switched from time due to crashes... unsure why...
    return -1*(unsigned long)(seconds); //Dividing by 100 keeps within correct bounds? not sure why this works
}

int main (int argc, const char * argv[])
{

	char *output = malloc(sizeof(char)*300);
	char *input = malloc(sizeof(char)*300);

	int Np, Nn, tmax, i, j, k, l, m, t, r, z, b, c, iter, nPna, nPpa, nSna, nSpa, nPnb, nPpb, nSnb, nSpb, nWa, nWb;
	int ntota, ntotb, deltaPn, deltaPp, deltaSn, deltaSp, deltaW, count;
	int count_1 = 0;
	int lengths[5] = {5, 7, 10, 30, 100};
	int end[2] = {10, 30};
	
	long double phiPo, phiSo, Ao, Bo, Ap, An, Bp, Bn, phiPpa, phiPna, phiPpb, phiPnb, phiSpa, phiSna, phiSpb, phiSnb, phiWa, phiWb;
	long double zeta, Xip, Xin, Xipa, Xina, Fa, Fb, Ftot0, Ftot1, delta, C;
	long double f_0, f_1, phi_u, dw;
	long double chi[2] = {0.0, 0.7};

	long double *Mp = calloc(16, sizeof(long double));
	long double *Mn = calloc(16, sizeof(long double));
	long double *psiT = calloc(4, sizeof(long double));
	long double *psin = calloc(4, sizeof(long double));
	long double *psip = calloc(4, sizeof(long double));
	long double frac_end_n, frac_end_p;


	FILE *inputfile;
	inputfile = fopen("Input.txt", "r");
	fscanf(inputfile, "phiPo = %Lf\n", &phiPo);
	fscanf(inputfile, "phiSo = %Lf\n", &phiSo);
	fscanf(inputfile, "Ao = %Lf\n", &Ao);
	fscanf(inputfile, "Bo = %Lf\n", &Bo);
	fscanf(inputfile, "zeta = %Lf\n", &zeta);
	fscanf(inputfile, "Np = %d\n", &Np);
	fscanf(inputfile, "Nn = %d\n", &Nn);
	fscanf(inputfile, "delta = %Lf\n", &delta);
	fclose(inputfile);
	
	time_t theTime;
	time(&theTime);
	

	
	
	long *idum = malloc(sizeof(long));
	*idum = initRan();
	
	ntota = 2000000;
	ntotb = 2000000;
	int dim = 4;
	
	//printf("%d %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf\n", t, phiPpa_ave/(long double)count, phiPna_ave/(long double)count, phiSpa_ave/(long double)count, phiSna_ave/(long double)count, phiPpb_ave/(long double)count, phiPnb_ave/(long double)count, phiSpb_ave/(long double)count, phiSnb_ave/(long double)count);
	
	FILE *outputfile;
	FILE *input_2;

	for (b = 0; b < 2; ++b)
	{
		for (r = 0; r < 2; ++r)
		{
			Np = end[r];
			sprintf(output, "Delta_ph_%d_%LF_bw_full_charles_dph_new.txt", Np, chi[b]);
			outputfile = fopen(output, "w");
			fprintf(outputfile, "Np\tNn\tf_+\tf_-\tphi_p+_coac\tphi_u\tphi_p-_coac\tphi_p+_coac\tphi_p-_coac\n");
			fclose(outputfile);

			for (z = 0; z < 5; ++z)
			{
				Nn = lengths[z];
				count = 0;

				sprintf(input, "%d_%d_%LF_sep_phis_check.txt", Np, Nn, chi[b]);
				input_2 = fopen(input, "r");

				fscanf(input_2, "phiPpa\tphiPna\tphiSpa\tphiSna\tDelta_W\tphiPpb\tphiPnb\tPhiSpb\tPhiSnb\n");
				
				while (!feof(input_2))
				{
					fscanf(input_2, "%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\n", &phiPpa, &phiPna, &phiSpa, &phiSna, &dw, &phiPpb, &phiPnb, &phiSpb, &phiSnb);
					count += 1;
				}
				fclose(input_2);


				long double *all_ppa = calloc(count, sizeof(long double));
				long double *all_pna = calloc(count, sizeof(long double));
				long double *all_spa = calloc(count, sizeof(long double));
				long double *all_sna = calloc(count, sizeof(long double));
				long double *all_dw = calloc(count, sizeof(long double));
				long double *all_ppb = calloc(count, sizeof(long double));
				long double *all_pnb = calloc(count, sizeof(long double));
				long double *all_spb = calloc(count, sizeof(long double));
				long double *all_snb = calloc(count, sizeof(long double));

				count = 0;

				input_2 = fopen(input, "r");
				
				fscanf(input_2, "phiPpa\tphiPna\tphiSpa\tphiSna\tDelta_W\tphiPpb\tphiPnb\tPhiSpb\tPhiSnb\n");

				while (!feof(input_2))
				{
					fscanf(input_2, "%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\n", &phiPpa, &phiPna, &phiSpa, &phiSna, &dw, &phiPpb, &phiPnb, &phiSpb, &phiSnb);
					all_ppa[count] = phiPpa;
					all_pna[count] = phiPna;
					all_spa[count] = phiSpa;
					all_sna[count] = phiSna;
					all_ppb[count] = phiPpb;
					all_pnb[count] = phiPnb;
					all_dw[count] = dw;
					all_spb[count] = phiSpb;
					all_snb[count] = phiSnb;
					count += 1;
				}
				
				fclose(input_2);
				count_1 = 0;

				for (c = 0; c < count; ++c)
				{
					if (all_dw[c] > 1e-2)
					{
						count_1 += 1;
					} 
				}

				if (count_1 > 0)
				{
					phiPpa = all_ppa[0];
					phiPna = all_pna[0];
					phiSpa = all_spa[0];
					phiSna = all_sna[0];
					phiPpb = all_ppb[0];
					phiPnb = all_pnb[0];
					phiSpb = all_spb[0];
					phiSnb = all_snb[0];
					
					Ap = Ao*phiSpa; An = Ao*phiSna;
					Bp = Bo*phiPpa; Bn = Bo*phiPna;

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

				#include "DefineMatrix_diff_bw_multiple.h"
					
					Xip = TM(psiT, psip, Mp, Np, dim);
					Xin = TM(psiT, psin, Mn, Nn, dim);
					
					delta = 0.00001;
					C = expl(delta);
					
				#include "DefineMatrix_dev_diff_bw_multiple.h"
					
					Xipa = TM(psiT, psip, Mp, Np, dim);
					Xina = TM(psiT, psin, Mn, Nn, dim);
					
					f_0 = (logl(Xipa)-logl(Xip))/(delta*(long double)Np);
					f_1 = (logl(Xina)-logl(Xin))/(delta*(long double)Nn);
					phi_u = 1 - (1 - phiPna*f_0)*phiPpa;
					
					printf("%d\t%d\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\n", Np, Nn, f_0, f_1, phiPpa, phiPna, phi_u, phiPpb, phiPnb);
				    outputfile = fopen(output, "a");
				    fprintf(outputfile, "%d\t%d\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\t%LF\n", Np, Nn, f_0, f_1, phiPpa, phiPna, phi_u, phiPpb, phiPnb);
				    fclose(outputfile);
				}
		  	}
		}
	}
	
    return 0;
}











