!  SGETRI_D: Forward-mode tangent for SGETRI (inverse from LU factors).
!
!  Primal (LAPACK): SGETRI assumes A already holds SGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal SGETRF call).
!  For fixed pivots, d(inv(A)) = -inv(A) dA inv(A) (Giles 2008 matrix cookbook).
!
!  On entry A holds LU factors from SGETRF and IPIV from that factorization; AD is dA
!  for the original (unfactored) matrix.
!  On exit A holds inv(A) and AD holds d(inv(A)).
!
!  WORK, LWORK are passed to SGETRI (LAPACK workspace). Require LWORK >= MAX(1,N).
!  Local scratch is used for GEMM.
!  =====================================================================
SUBROUTINE SGETRI_D(N, A, AD, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(INOUT) :: A(LDA, *)
  REAL, INTENT(INOUT) :: AD(LDA, *)
  REAL, INTENT(INOUT) :: WORK(*)
  REAL, ALLOCATABLE :: DASAVE(:, :), WTMP(:, :)

  INTEGER :: I, J
  REAL, PARAMETER :: ONE = 1.0e0, MONE = -1.0e0, ZERO = 0.0e0

  EXTERNAL :: SGETRI, SGEMM

  INFO = 0
  IF (N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < MAX(1, N)) THEN
    INFO = -7
    RETURN
  END IF

  ALLOCATE(DASAVE(LDA, N), WTMP(LDA, N))
  DO J = 1, N
    DO I = 1, N
      DASAVE(I, J) = AD(I, J)
    END DO
  END DO

  CALL SGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(DASAVE, WTMP)
    RETURN
  END IF

  CALL SGEMM('N', 'N', N, N, N, MONE, A, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
  CALL SGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, AD, LDA)

  DEALLOCATE(DASAVE, WTMP)

END SUBROUTINE SGETRI_D
