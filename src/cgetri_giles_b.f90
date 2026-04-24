!  CGETRI_B: Reverse mode for Y = inv(A) after a successful CGETRI.
!
!  On entry A holds inv(A) and ADB the cotangent on Y (Frobenius inner product).
!  The adjoint on A is A_bar = -inv(A)^T ADB inv(A)^T = -A^T ADB A^T.
!
!  A is unchanged on exit; ADB is overwritten with the cotangent on A before inversion.
!  Local scratch is used for GEMM.
!  =====================================================================
SUBROUTINE CGETRI_B(N, A, ADB, LDA, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(IN) :: A(LDA, *)
  COMPLEX, INTENT(INOUT) :: ADB(LDA, *)
  COMPLEX, ALLOCATABLE :: WTMP(:, :)

  COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0), MONE = (-1.0e0, 0.0e0), ZERO = (0.0e0, 0.0e0)

  EXTERNAL :: CGEMM

  INFO = 0
  IF (N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(WTMP(LDA, N))

  CALL CGEMM('C', 'N', N, N, N, ONE, A, LDA, ADB, LDA, ZERO, WTMP, LDA)
  CALL CGEMM('N', 'C', N, N, N, MONE, WTMP, LDA, A, LDA, ZERO, ADB, LDA)

  DEALLOCATE(WTMP)

END SUBROUTINE CGETRI_B
