//#include <stdlib.h>
//#include <mpi.h>
#include <time.h>
#include <petscksp.h>
#include <petscsys.h>
#include <petscvec.h>
#include <petscmath.h>
#include <slepcsys.h>
#include <slepcsvd.h>
#include "petscsys.h"
#include <utmpx.h>

static char help[] = "Computes SVD of sparse matrix.\n\n"
                     "Usage: ./svd -file A_file_name -fileb b_file_name -filex solution_file_name\n";

#undef __FUNCT__
#define __FUNCT__ "main"
int main(int argc, char **argv)
{
   /*  A COMPLETAR: DECLARACION DE VARIABLES*/
	PetscBool flg;
	// rutas de A, b y salida x
	char filename[PETSC_MAX_PATH_LEN], filenameb[PETSC_MAX_PATH_LEN], filenamex[PETSC_MAX_PATH_LEN];  
	PetscViewer viewer, fdout;   // viewer para cargar datos y guardar resultados
	Mat A;                       // matriz A del problema
	Vec b, x, u, v;              // vectores: datos, solucion y vectores singulares
	SVD svd;                     // solver SVD de SLEPc
	PetscInt m, n, bsize, its, nconv, i;  // tamaños, iteraciones, valores convergidos e indice
	PetscReal sigma;             // valor singular
	PetscScalar alpha;           // factor u^T*b dividido por sigma
   // variables para medir tiempo
	PetscLogDouble t1, t2;
	PetscLogDouble t_svd_ini, t_svd_fin;
	PetscLogDouble t_pinv_ini, t_pinv_fin;
	PetscReal sigma_min = PETSC_MAX_REAL;
	PetscReal sigma_max = 0.0;

	/*  A COMPLETAR: Inicializar PETSc (PetscFunctionBeginUser; PetscInitialize) */
   PetscFunctionBeginUser;
   PetscCall(SlepcInitialize(&argc, &argv, NULL, help));

	/*  A COMPLETAR: Medir tiempos
		EJEMPLO:
	    PetscCall(PetscTime(&t1));
   		...
   		PetscCall(PetscTime(&t2));
   		PetscCall(PetscPrintf(PETSC_COMM_WORLD," Elapsed Time: %f\n",t2-t1));*/
   PetscCall(PetscTime(&t1));

	/*	A COMPLETAR: Leer Datos de entrada: rutas matriz A, vector b y vector x 
		EJEMPLO:
		PetscCall(PetscOptionsGetString(NULL,NULL,"-file",filename,sizeof(filename),&flg));
	    PetscCheck(flg,PETSC_COMM_WORLD,PETSC_ERR_USER_INPUT,"Must indicate a file name with the -file option"); */
    PetscCall(PetscOptionsGetString(NULL, NULL, "-file", filename, sizeof(filename), &flg));
    PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Se debe inficar el nombre del fichero A con -file");
	PetscCall(PetscOptionsGetString(NULL, NULL, "-fileb", filenameb, sizeof(filenameb), &flg));
	PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Se debe inficar el nombre del fichero b con -fileb");
	PetscCall(PetscOptionsGetString(NULL, NULL, "-filex", filenamex, sizeof(filenamex), &flg));
	PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Se debe inficar el nombre del fichero x con -filex");


	/*	A COMPLETAR: Leer los datos de los ficheros (matriz A, vector b)

		EJEMPLO:
		PetscCall(PetscViewerBinaryOpen(PETSC_COMM_WORLD,filename,FILE_MODE_READ,&viewer));
		PetscCall(MatCreate(PETSC_COMM_WORLD,&A));
		PetscCall(MatSetFromOptions(A));
		PetscCall(MatLoad(A,viewer));
		PetscCall(PetscViewerDestroy(&viewer));*/
    PetscCall(PetscViewerBinaryOpen(PETSC_COMM_WORLD, filename, FILE_MODE_READ, &viewer));
    PetscCall(MatCreate(PETSC_COMM_WORLD, &A));
    PetscCall(MatSetFromOptions(A));
    PetscCall(MatLoad(A, viewer));
    PetscCall(PetscViewerDestroy(&viewer));

    PetscCall(PetscViewerBinaryOpen(PETSC_COMM_WORLD, filenameb, FILE_MODE_READ, &viewer));
    PetscCall(VecCreate(PETSC_COMM_WORLD, &b));
    PetscCall(VecSetFromOptions(b));
    PetscCall(VecLoad(b, viewer));
    PetscCall(PetscViewerDestroy(&viewer));

	/*	A COMPLETAR: Crear vector x (solucion) inicializado a 0
		EJEMPLO:
		PetscCall(VecCreate(PETSC_COMM_WORLD, &u));
		PetscCall(VecSetSizes(u, PETSC_DECIDE, dim));
		PetscCall(VecSetFromOptions(u));
		PetscCall(VecSet...*/
    PetscCall(MatGetSize(A, &m, &n));
    PetscCall(VecGetSize(b, &bsize));
    PetscCheck(bsize == m, PETSC_COMM_WORLD, PETSC_ERR_ARG_SIZ, "El tamaño de b (%" PetscInt_FMT ") debe coincidir con el número de filas de A (%" PetscInt_FMT ")", bsize, m);

    PetscCall(MatCreateVecs(A, &x, &u));
    PetscCall(VecDuplicate(x, &v));
    PetscCall(VecSet(x, 0.0));

		/*	A COMPLETAR: Configurar solver SVD 
		FUNCIONES:
		SVDSetOperators
		SVDSetFromOptions */
    PetscCall(SVDCreate(PETSC_COMM_WORLD, &svd));
    PetscCall(SVDSetOperators(svd, A, NULL));
    PetscCall(SVDSetProblemType(svd, SVD_STANDARD));
    PetscCall(SVDSetFromOptions(svd));

		/*	A COMPLETAR: Ejecutar solver SVD
		FUNCIONES:
		SVDSolve */
    PetscCall(PetscTime(&t_svd_ini));
	PetscCall(SVDSolve(svd));
	PetscCall(PetscTime(&t_svd_fin));
		
		/*	A COMPLETAR: Extraer datos de la solución del solver SVD
		FUNCIONES:
		Buscar las funciones para extraer numero de valores singulares calculados y numero de iteraciones realizadas*/
    PetscCall(SVDGetConverged(svd, &nconv));
    PetscCall(SVDGetIterationNumber(svd, &its));
    PetscCheck(nconv > 0, PETSC_COMM_WORLD, PETSC_ERR_NOT_CONVERGED, "SVD did not compute any singular triplets");

      /* A COMPLETAR: Bucle FOR para extraer datos de la solución del solver SVD y operación x=V*sigma^-1*Ut*b
      FUNCIONES:
      SVDGetSingularTriplet(svd, i, &sigma, u, v);
      VecDot 
      VecScale
      VecAXPBY */
    PetscCall(PetscTime(&t_pinv_ini));
    for (i = 0; i < nconv; i++) {
      PetscCall(SVDGetSingularTriplet(svd, i, &sigma, u, v));
      if (sigma > PETSC_MACHINE_EPSILON) {
         PetscCall(VecDot(u, b, &alpha));
         alpha = alpha / sigma;
         PetscCall(VecScale(v, alpha));
         PetscCall(VecAXPBY(x, 1.0, 1.0, v));
      }
	  if (sigma < sigma_min) sigma_min = sigma;
	  if (sigma > sigma_max) sigma_max = sigma;
    }
    PetscCall(PetscTime(&t_pinv_fin));

		/*	A COMPLETAR: Almacenar la solucion en formato MATLAB
		FUNCIONES:
		PetscViewerASCIIOpen(...)
		PetscViewerPushFormat(fdout,PETSC_VIEWER_ASCII_MATLAB);
		VecView(x, fdout);
		PetscViewerPopFormat(fdout);
		PetscViewerDestroy(&fdout);*/
    PetscCall(PetscViewerASCIIOpen(PETSC_COMM_WORLD, filenamex, &fdout));
    PetscCall(PetscViewerPushFormat(fdout, PETSC_VIEWER_ASCII_MATLAB));
    PetscCall(VecView(x, fdout));
    PetscCall(PetscViewerPopFormat(fdout));
    PetscCall(PetscViewerDestroy(&fdout));

		/*A COMPLETAR: Destruir matrices, vectores y finalizar entorno
		FUNCIONES:
		MatDestroy
		VecDestroy
      SVDDestroy
		PetscFinalize
		*/
    PetscCall(MatDestroy(&A));
    PetscCall(VecDestroy(&b));
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&u));
    PetscCall(VecDestroy(&v));
    PetscCall(SVDDestroy(&svd));

		/*A COMPLETAR: Mostrar datos de tiempos*/
    PetscCall(PetscTime(&t2));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Valores singulares: %" PetscInt_FMT "\n", nconv));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Iteraciones: %" PetscInt_FMT "\n", its));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Tiempo total: %f\n", t2 - t1));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Tiempo solo SVD: %f\n", t_svd_fin - t_svd_ini));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Tiempo pseudoinversa + multiplicacion: %f\n", t_pinv_fin - t_pinv_ini));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Valor singular minimo: %g\n", (double)sigma_min));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Valor singular maximo: %g\n", (double)sigma_max));

    PetscCall(SlepcFinalize());
		
	return 0;
}
