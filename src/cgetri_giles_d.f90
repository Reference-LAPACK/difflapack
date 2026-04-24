!  CGETRI_D: Forward-mode tangent for CGETRI (inverse from LU factors).
!
!  Primal (LAPACK): CGETRI assumes A already holds CGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal CGETRF call).
!  For fixed pivots, d(inv(A)) = -inv(A) dA inv(A) (Giles 2008 matrix cookbook).
!
!  On entry A holds LU factors from CGETRF and IPIV from that factorization; AD is dA
!  for the original (unfactored) matrix.
!  On exit A holds inv(A) and AD holds d(inv(A)).
!
!  WORK, LWORK are passed to CGETRI (LAPACK workspace). Require LWORK >= MAX(1,N).
!  Local scratch is used for GEMM.
!  =====================================================================
SUBROUTINE CGETRI_D(N, A, AD, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(INOUT) :: A(LDA, *)
  COMPLEX, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX, INTENT(INOUT) :: WORK(*)
  COMPLEX, ALLOCATABLE :: DASAVE(:, :), WTMP(:, :)

  INTEGER :: I, J
  COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0), MONE = (-1.0e0, 0.0e0), ZERO = (0.0e0, 0.0e0)

  EXTERNAL :: CGETRI, CGEMM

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

  CALL CGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(DASAVE, WTMP)
    RETURN
  END IF

  CALL CGEMM('N', 'N', N, N, N, MONE, A, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
  CALL CGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, AD, LDA)

  DEALLOCATE(DASAVE, WTMP)

END SUBROUTINE CGETRI_D
