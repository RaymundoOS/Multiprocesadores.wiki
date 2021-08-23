Ejecutar el código de integral definida por método del trapecio (paralelizado) y defina el número de threads óptimo para su solución usando 1𝑥10 puntos en el intervalo de [0,1] de la función 4/(1+𝑥2). Realice una gráfica mostrando la forma en que cada uno de los threads solicitados atiende el llamado de servicio. Trabajo individual en formato de reporte. 


Mi computadora
* Linux Mint 20.1 Cinammon
* Linux Kernel 5.4.0
* Intel Core i3-2330M @2.20 Ghz x 2 (2 nucleo y 4 subprocesos)
* RAM 4 GB
* Gráfica Integrada de Intel

Código utilizado

`
#include<stdio.h>
#include<omp.h>
static long num_pasos = 100000000;
double paso;`


void main()
{
    int NUM_THREADS, j;
    for(NUM_THREADS=1; NUM_THREADS<1000; NUM_THREADS++){

    int i, nthreads;
    double pi, sum[NUM_THREADS];
    paso = 1.0/num_pasos;
    omp_set_num_threads(NUM_THREADS);
    const double startTime = omp_get_wtime();
    #pragma omp parallel
    {
        int i, id, nthrds; double x;
        id = omp_get_thread_num();
        nthrds = omp_get_num_threads();
        if(id==0)
            nthreads=nthrds;
            for (i=id, sum[id]=0.0; i<num_pasos; i=i+nthrds)
            {
                x=(i+0.5)*paso;
                sum[id]+=4.0/(1.0+x*x);
            }
    }

    for (i=0,pi=0.0;i<nthreads;i++){
        pi+=sum[i]*paso;
    }
    const double endTime = omp_get_wtime();
    printf("%d. pi = (%lf)\n", NUM_THREADS, pi);
    printf("tomo (%lf) segundos\n", (endTime - startTime));
    }

Resultado

![Graph (Thread vs Time of execution)](https://user-images.githubusercontent.com/49320379/130520156-ec79c958-fb2d-49a4-9c76-930b90b4bd3d.png)

Se puede observar que a partir de los 25 threads se estabiliza con un promedio de .51 segundos , la prueba la realice después con 1000 threads pero el valor sigue constante.