PROGRAM example_convex

USE TypesDef, ONLY: dp
USE PolyhedronMesh, ONLY: t_polyhedron, MeshReader
USE OPC4D_Parallel_Tensor_Module, ONLY: OPC4D_Parallel_Tensor
USE OMP_LIB, ONLY: omp_get_wtime, omp_set_num_threads, omp_set_dynamic

IMPLICIT NONE

!***********************************************************************
!
!   Benchmark della costruzione della regola di quadratura 4D tensoriale.
!   I risultati vengono salvati in benchmark_quadratura.csv.
!
!   Descrizione:
!       Questo esempio dimostra l'utilizzo del metodo
!       OptimalPolyCuba4D Tensor parallelizzato con OpenMP per
!       l'integrazione di una funzione su un dominio spazio-temporale,
!       ottenuto dalla deformazione lineare di un poliedro convesso.
!
!***********************************************************************

!***********************************************************************
!   Dichiarazione delle variabili
!***********************************************************************

INTEGER, PARAMETER              :: n_ade = 15
INTEGER, PARAMETER              :: n_config = 4
INTEGER, PARAMETER              :: thread_list(n_config) = [2, 4, 8, 16]
INTEGER                         :: ade, n_threads, j
INTEGER                         :: n_vertici, n_facce
REAL(dp)                        :: Integrale, IntegraleSeriale
REAL(dp)                        :: tempoSeriale, tempoParallelo
REAL(dp)                        :: speedup, efficienza, erroreIntegrale
INTEGER                         :: n_punti
REAL(dp), ALLOCATABLE           :: XYZT(:,:)
REAL(dp), ALLOCATABLE           :: W(:)
REAL(dp)                        :: t_start, t_end

TYPE(t_polyhedron)              :: poly

CHARACTER(LEN=256)              :: vertici_file
CHARACTER(LEN=256)              :: vertici_new_file
CHARACTER(LEN=256)              :: tri_file
INTEGER                         :: csv_unit

!***********************************************************************
!   Parametri e caricamento mesh
!***********************************************************************

CALL omp_set_dynamic(.FALSE.)

WRITE(*,'(A)')
WRITE(*,'(A)') '**************************************************************'
WRITE(*,'(A)') '                 OPTIMALPOLYCUBA4D TENSOR'
WRITE(*,'(A)') '        Cubatura su Dominio Poliedrale Convesso in Movimento'
WRITE(*,'(A)') '**************************************************************'
WRITE(*,'(A)')

! Percorsi relativi alla cartella examples.
vertici_file     = 'concave_vertex.dat'
vertici_new_file = 'concave_vertex_new.dat'
tri_file         = 'concave_tri.dat'

! Lettura della mesh superficiale triangolare iniziale e finale.
CALL MeshReader(vertici_file, vertici_new_file, tri_file, poly)

n_vertici = SIZE(poly%vertici,1)
n_facce   = SIZE(poly%facce,1)

WRITE(*,'(A,I0)') 'Numero di vertici:     ', n_vertici
WRITE(*,'(A,I0)') 'Numero di facce:       ', n_facce

!***********************************************************************
!   Definizione funzione integranda
!***********************************************************************

OPEN(NEWUNIT=csv_unit, FILE='benchmark_quadratura.csv', STATUS='REPLACE', ACTION='WRITE')
WRITE(csv_unit,'(A)') 'ade,modalita,n_threads,tempo_s,n_punti,integrale,speedup,efficienza,errore_integrale'

DO ade = 1, n_ade
    WRITE(*,'(/,A,I0,A,I0)') 'Cambio ade: ', ade, ' di ', n_ade

    CALL omp_set_num_threads(1)
    t_start = omp_get_wtime()
    CALL OPC4D_Parallel_Tensor(ade, poly%vertici, poly%vertici_new, &
        poly%facce, 'GJCC', XYZT, W)
    t_end = omp_get_wtime()
    tempoSeriale = t_end - t_start
    n_punti = SIZE(W)
    IntegraleSeriale = SUM(W)

    WRITE(csv_unit,'(I0,A,ES24.16,A,I0,A,ES24.16,A,ES24.16,A,ES24.16,A,ES24.16)') &
        ade, ',seriale,1,', tempoSeriale, ',', n_punti, ',', IntegraleSeriale, ',', &
        1.0_dp, ',', 1.0_dp, ',', 0.0_dp

    DO j = 1, n_config
        n_threads = thread_list(j)
        CALL omp_set_num_threads(n_threads)
        t_start = omp_get_wtime()
        CALL OPC4D_Parallel_Tensor(ade, poly%vertici, poly%vertici_new, &
            poly%facce, 'GJCC', XYZT, W)
        t_end = omp_get_wtime()
        tempoParallelo = t_end - t_start
        n_punti = SIZE(W)
        Integrale = SUM(W)
        speedup = tempoSeriale / MAX(tempoParallelo, TINY(1.0_dp))
        efficienza = speedup / REAL(n_threads, dp)
        erroreIntegrale = ABS(Integrale - IntegraleSeriale)

        WRITE(csv_unit,'(I0,A,I0,A,ES24.16,A,I0,A,ES24.16,A,ES24.16,A,ES24.16,A,ES24.16)') &
            ade, ',parallelo,', n_threads, ',', tempoParallelo, ',', n_punti, ',', &
            Integrale, ',', speedup, ',', efficienza, ',', erroreIntegrale
    END DO

    IF (ALLOCATED(XYZT)) DEALLOCATE(XYZT)
    IF (ALLOCATED(W)) DEALLOCATE(W)
END DO

CLOSE(csv_unit)
WRITE(*,'(A)') 'Benchmark completato: benchmark_quadratura.csv'

CONTAINS

!***********************************************************************
!   Funzione integranda
!
!   Modificare esclusivamente questa funzione per cambiare
!   l'integranda dell'esempio.
!***********************************************************************

REAL(dp) FUNCTION f(x,y,z,tau)

    IMPLICIT NONE

    REAL(dp), INTENT(IN) :: x
    REAL(dp), INTENT(IN) :: y
    REAL(dp), INTENT(IN) :: z
    REAL(dp), INTENT(IN) :: tau

    f = 1.0_dp

END FUNCTION f

END PROGRAM example_convex
