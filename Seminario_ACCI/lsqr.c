#include <time.h>
#include <petscksp.h>
#include <petscsys.h>
#include <petscvec.h>
#include <petscmath.h>

static char help[] = "Uses lsqr to reconstruct a CT image using its projections b and its system matrix A.\n\n" 
"Usage: ./lsqr -file A_file_name -fileb b_file_name -filex solution_file_name\n";

#undef __FUNCT__
#define __FUNCT__ "main"

int main(int argc, char **argv)
{
	/*  A COMPLETAR: DECLARACION DE VARIABLES*/
	PetscBool flg;
	// ficheros: matriz A, vector b y salida x
	char filename[PETSC_MAX_PATH_LEN], filenameb[PETSC_MAX_PATH_LEN], filenamex[PETSC_MAX_PATH_LEN];  
	PetscViewer viewer, fdout;   // viewer para cargar datos y guardar resultados
	Mat A;                       // matriz A del problema
	Vec b, x;                    // vector de datos b y vector solucion x
	KSP ksp;                     // objeto solver de PETSc
	PC pc;                       // precondicionador del solver
	PetscInt m, n, bsize, its;   // tamaños de matriz/vector y numero de iteraciones
	KSPConvergedReason reason;   // razon de convergencia o parada del metodo
	PetscLogDouble t1, t2;       // variables para medir el tiempo de ejecucion
	PetscReal rnorm;             // norma del residuo al terminar

	/*  A COMPLETAR: Inicializar PETSc (PetscFunctionBeginUser; PetscInitialize) */
	PetscFunctionBeginUser;
	// PetscCall wrapper para gestionar errores.
	// Se inicializa petsc
	PetscCall(PetscInitialize(&argc, &argv, NULL, help));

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
	PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Se debe inficar el nombre del fichero B con -fileb");
	PetscCall(PetscOptionsGetString(NULL, NULL, "-filex", filenamex, sizeof(filenamex), &flg));
	PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Se debe inficar el nombre del fichero X con -filex");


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

	PetscCall(VecCreate(PETSC_COMM_WORLD, &x));
	PetscCall(VecSetSizes(x, PETSC_DECIDE, n));
	PetscCall(VecSetFromOptions(x));
	PetscCall(VecSet(x, 0.0));

		/*	A COMPLETAR: Configurar solver KSP sin precondicionador, tipo KSPLSQR, 
		FUNCIONES:
		KSPSetOperators
		KSPGetPC(ksp, &pc)
		PCSetType(pc, PCNONE)
		KSPSetType
		KSPSetFromOptions */
	PetscCall(KSPCreate(PETSC_COMM_WORLD, &ksp));
	PetscCall(KSPSetOperators(ksp, A, A));
	PetscCall(KSPGetPC(ksp, &pc));
	PetscCall(PCSetType(pc, PCNONE));
	PetscCall(KSPSetType(ksp, KSPLSQR));
	PetscCall(KSPSetFromOptions(ksp));

		/*	A COMPLETAR: Ejecutar solver KSP 
		FUNCIONES:
		KSPSolve */
	PetscCall(KSPSolve(ksp, b, x));
		
		/*	A COMPLETAR: Extraer datos de la solución del solver KSP 
		FUNCIONES:
		Buscar las funciones para extraer el motivo de parada y numero de iteraciones realizadas*/
	PetscCall(KSPGetIterationNumber(ksp, &its));
	PetscCall(KSPGetConvergedReason(ksp, &reason));
	PetscCall(KSPGetResidualNorm(ksp, &rnorm));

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
		KSPDestroy
		PetscFinalize
		*/
	PetscCall(MatDestroy(&A));
	PetscCall(VecDestroy(&b));
	PetscCall(VecDestroy(&x));
	PetscCall(KSPDestroy(&ksp));

		/*A COMPLETAR: Mostrar datos de tiempos*/
	PetscCall(PetscTime(&t2));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Iteraciones: %" PetscInt_FMT "\n", its));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Convergencia: %" PetscInt_FMT "\n", (PetscInt)reason));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Error: %g\n", (double)rnorm));
	PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Tiempo de ejecución: %f\n", t2 - t1));

	PetscCall(PetscFinalize());

	return 0;
}

	
	
