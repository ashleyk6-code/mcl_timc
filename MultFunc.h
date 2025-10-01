long double TM(long double *psiT, long double *psi, long double *M, int N, int dim)
{
	int i, j, k, n;
	long double *psi_tempa = calloc(dim, sizeof(long double));
	long double *psi_tempb = calloc(dim, sizeof(long double));
	long double xi;
	
	for(i = 0; i<dim; ++i)
	{
		psi_tempa[i] = 0.0;
		for(j = 0; j<dim; ++j)
		{
			psi_tempa[i] += M[i*dim+j]*psi[j];
		}
	}
	for(n = 2; n<N-1; ++n)
	{
		for(i = 0; i<dim; ++i)
		{
			psi_tempb[i] = 0.0;
			for(j = 0; j<dim; ++j)
			{
				psi_tempb[i] += M[i*dim+j]*psi_tempa[j];
			}
		}
		for(i = 0; i<dim; ++i)
		{
			psi_tempa[i] = psi_tempb[i];
		}
	}
	xi = 0.0;
	for(i = 0; i<dim; ++i)
	{
		xi += psi_tempa[i]*psiT[i];
	}
	
	free(psi_tempa);
	free(psi_tempb);
	
	return xi;

	
}
