Código utilizado

#include <stdio.h>
#include <omp.h>

static long num_paso = 10000000; 
double paso;

void main(int argc, char const *argv[])
{
    int NUM_THREADS, j;
    for(NUM_THREADS=1; NUM_THREADS<1000; NUM_THREADS++){
	int i, nthreads; 
    double pi, sum[NUM_THREADS];
	paso = 1.0/num_paso; 
	omp_set_num_threads(NUM_THREADS);
	const double start = omp_get_wtime();
	#pragma omp parallel
	{
		int i, id, nthrds; 
		double x;
		id = omp_get_thread_num(); 
		nthrds = omp_get_num_threads();
		if (id == 0)
		{
			nthreads = nthrds;
		}
		for (i = id, sum[id] = 0.0; i < num_paso;i=i+nthrds)
		{
			x = (i+0.5)*paso+1;
			sum[id]+=(1/x);
		}
	}
	for (i=0,pi=0.0;i<nthreads;i++) {
		pi+=sum[i]*paso;
	}
	const double end = omp_get_wtime();
	printf("%lf \n", (end - start));
    }
}

Gráfica
![Gráfica de Threads Vs Tiempo (ms)](https://user-images.githubusercontent.com/49320379/131438454-a531d9b1-2f38-43ea-b50f-5461cf1bc6c5.png)

Al igual que el problema aanterior tuvimos una establización alrededor de 0.05 con aproxumadamente 20 threads