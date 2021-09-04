Desarrollar 2 programas que resuelvan las siguientes ecuaciones diferenciales de forma numérica usando el método de Runge-Kutta de orden 4:

https://user-images.githubusercontent.com/49320379/132082790-5c19daad-b4d7-42a8-af14-dd0895b0729e.png

en el intervalo [0,π] (con 50, mil puntos en el intervalo de evaluación). Para todas las ecuaciones la condición inicial es y(0)=π/4

. Se debe de entregar un archivo por cada una de las soluciones determinadas en el programa.

Uno de los programas a desarrollar deberá hacerlo de forma secuencial y el otro en forma paralela usando task level parallelism (TLP). Realizar la documentación en Github y mostrar los tiempos de ejecución de cada uno de los programas.

Código del secuencial

`
#include <stdio.h>
#include <math.h>
#include <omp.h>

void runge_k1(int n,  int rhe, char d[]){
	FILE *fptr;
	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(t*exp(3*t)-2*w);
		k2= h*((t+h/2.0)*exp(3*(t+h/2.0))-2*(w+k1/2.0));
		k3= h*((t+h/2.0)*exp(3*(t+h/2.0))-2*(w+k2/2.0));
		k4= h*((t+h)*exp(3*(t+h))-2*(w+k3));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void runge_k2(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(1+pow(t-w,2));
		k2= h*(1+pow((t+h/2.0)-(w+k1/2.0),2));
		k3= h*(1+pow((t+h/2.0)-(w+k2/2.0),2));
		k4= h*(1+pow((t+h)-(w+k3),2));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void runge_k3(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(1+t/w);
		k2= h*(1+(t+h/2.0)/(w+k1/2.0));
		k3= h*(1+(t+h/2.0)/(w+k2/2.0));
		k4= h*(1+(t+h)/(w+k3));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}


void runge_k4(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(cos(2*t*w)+sin(3*t*w));
		k2= h*(cos(2*(t+h/2.0)*(w+k1/2.0))+sin(3*(t+h/2.0)*(w+k1/2.0)));
		k3= h*(cos(2*(t+h/2.0)*(w+k2/2.0))+sin(3*(t+h/2.0)*(w+k2/2.0)));
		k4= h*(cos(2*(t+h)*(w+k3))+sin(3*(t+h)*(w+k3)));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void main(int argc, char const *argv[])
{
	const double start = omp_get_wtime();
	int N = 50000;
	runge_k1(N, 1, "runge_kns_1.txt");
	runge_k2(N, 2, "runge_kns_2.txt");
	runge_k3(N, 3, "runge_kns_3.txt");
	runge_k4(N, 4, "runge_kns_4.txt");
	const double end = omp_get_wtime();
	printf("tomo (%lf) segundos\n", (end - start));
}
`

Código Parallel

`
#include <stdio.h>
#include <math.h>
#include <omp.h>

void runge_k1(int n,  int rhe, char d[]){
	FILE *fptr;
	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(t*exp(3*t)-2*w);
		k2= h*((t+h/2.0)*exp(3*(t+h/2.0))-2*(w+k1/2.0));
		k3= h*((t+h/2.0)*exp(3*(t+h/2.0))-2*(w+k2/2.0));
		k4= h*((t+h)*exp(3*(t+h))-2*(w+k3));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void runge_k2(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(1+pow(t-w,2));
		k2= h*(1+pow((t+h/2.0)-(w+k1/2.0),2));
		k3= h*(1+pow((t+h/2.0)-(w+k2/2.0),2));
		k4= h*(1+pow((t+h)-(w+k3),2));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void runge_k3(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(1+t/w);
		k2= h*(1+(t+h/2.0)/(w+k1/2.0));
		k3= h*(1+(t+h/2.0)/(w+k2/2.0));
		k4= h*(1+(t+h)/(w+k3));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}


void runge_k4(int n,  int rhe, char d[]){
	FILE *fptr;

	fptr=fopen(d,"w");
	printf("Numero de pasos:%d Atendido por thread:%d\n", n,rhe);
	fprintf(fptr, "Datos que encuentra el metodo de Euler(variable ind.\t variable dep.\t numero de thread)\n");
	double h,t,w,ab,k1,k2,k3,k4;
	double w0=M_PI/4,a=0,b=M_PI;
	int i;
	w=w0;
	fprintf(fptr, "%f\t %f\n", a, w);
	for(i=0;i<=n;i++){
		h=(b-a)/n;
		t=a+(h*i);
		ab=t*t;
		k1= h*(cos(2*t*w)+sin(3*t*w));
		k2= h*(cos(2*(t+h/2.0)*(w+k1/2.0))+sin(3*(t+h/2.0)*(w+k1/2.0)));
		k3= h*(cos(2*(t+h/2.0)*(w+k2/2.0))+sin(3*(t+h/2.0)*(w+k2/2.0)));
		k4= h*(cos(2*(t+h)*(w+k3))+sin(3*(t+h)*(w+k3)));
		w=w+(1.0/6.0)*(k1+2.0*k2+2.0*k3+k4);
		fprintf(fptr, "%f\t %f\n", t, w);
	}
	fclose(fptr);
}

void main(int argc, char const *argv[])
{
	const double start = omp_get_wtime();
	int N = 50000;

	omp_set_num_threads(4);
	#pragma omp parallel 
	{
		#pragma omp sections
		{
			#pragma omp section
				runge_k1(N, 1, "runge_knp_1.txt");
			#pragma omp section
				runge_k2(N, 2, "runge_knp_2.txt");
			#pragma omp section
				runge_k3(N, 3, "runge_knp_3.txt");
			#pragma omp section
				runge_k4(N, 4, "runge_knp_4.txt");
		}
	}
	const double end = omp_get_wtime();
	printf("tomo (%lf) segundos\n", (end - start));
}
`

Foto de compilación

https://user-images.githubusercontent.com/49320379/132082993-49c9bdf6-6688-4ade-9cdc-3a803c55ebbe.png

Foto de documentos

https://user-images.githubusercontent.com/49320379/132083024-9fbb8e43-a193-4150-b254-d84d6702874e.png

Documentos creados
[runge_knp_1.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109215/runge_knp_1.txt)
[runge_knp_2.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109216/runge_knp_2.txt)
[runge_knp_3.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109218/runge_knp_3.txt)
[runge_knp_4.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109219/runge_knp_4.txt)
[runge_kns_1.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109217/runge_kns_1.txt)
[runge_kns_2.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109220/runge_kns_2.txt)
[runge_kns_3.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109221/runge_kns_3.txt)
[runge_kns_4.txt](https://github.com/RaymundoOS/Multiprocesadores/files/7109223/runge_kns_4.txt)
