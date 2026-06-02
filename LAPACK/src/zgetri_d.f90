!  ZGETRI_D: Forward-mode tangent for ZGETRI (inverse from LU factors).
!
!  Primal (LAPACK): ZGETRI assumes A already holds ZGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal ZGETRF call).
!  For fixed pivots, d(inv(A)) = -inv(A) dA inv(A) (Giles 2008 matrix cookbook).
!
!  On entry A holds LU factors from ZGETRF and IPIV from that factorization; AD is dA
!  for the original (unfactored) matrix.
!  On exit A holds inv(A) and AD holds d(inv(A)).
!
!  WORK, LWORK are passed to ZGETRI (LAPACK workspace). Require LWORK >= MAX(1,N).
!  Local scratch is used for GEMM.
!  =====================================================================
SUBROUTINE ZGETRI_D(N, A, AD, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: WORK(*)
  COMPLEX*16, ALLOCATABLE :: DASAVE(:, :), WTMP(:, :)

  INTEGER :: I, J
  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0), MONE = (-1.0d0, 0.0d0), ZERO = (0.0d0, 0.0d0)

  EXTERNAL :: ZGETRI, ZGEMM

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

  CALL ZGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(DASAVE, WTMP)
    RETURN
  END IF

  CALL ZGEMM('N', 'N', N, N, N, MONE, A, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
  CALL ZGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, AD, LDA)

  DEALLOCATE(DASAVE, WTMP)

END SUBROUTINE ZGETRI_D
