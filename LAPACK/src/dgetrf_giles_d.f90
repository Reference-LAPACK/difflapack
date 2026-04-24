!  DGETRF_D: Forward-mode tangent for square DGETRF with fixed pivot sequence.
!
!  LAPACK factors A = P * L * U (DGETRF).  Differentiating P^T A = L U at fixed P gives
!    P^T dA = dL U + L dU.
!  With F = L^{-1} (P^T dA) U^{-1}, dL = L tril_-(F) and dU = triu(F) U (real case);
!  see Seth Axen, "Differentiating the LU decomposition" (2021), square case.
!
!  This routine calls DGETRF once, then overwrites AD with the tangent of the packed
!  LU factors in the same storage layout as DGETRF (strict lower = L, upper = U).
!
!  Square M = N only, with M, N >= 0 (same domain as reference *GETRF for that case;
!  N = 0 is a vacuous quick return).  Extend for general rectangular A separately if needed.
!
!  =====================================================================
SUBROUTINE DGETRF_D(M, N, A, AD, LDA, IPIV, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: AD(LDA, *)
  DOUBLE PRECISION :: WORK(LDA, N, 4)

  INTEGER :: I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

  EXTERNAL :: DGETRF, DLASWP, DTRSM, DTRMM

  INFO = 0
  IF (M < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (M /= N) THEN
    INFO = -3
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  CALL DGETRF(M, N, A, LDA, IPIV, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  DO J = 1, N
    DO I = 1, N
      WORK(I, J, 1) = AD(I, J)
    END DO
  END DO

  CALL DLASWP(N, WORK(1, 1, 1), LDA, 1, N, IPIV, 1)
  CALL DTRSM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
  CALL DTRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        WORK(I, J, 2) = WORK(I, J, 1)
      ELSE
        WORK(I, J, 2) = 0.0d0
      END IF
    END DO
  END DO
  CALL DTRMM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WORK(1, 1, 2), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I <= J) THEN
        WORK(I, J, 3) = WORK(I, J, 1)
      ELSE
        WORK(I, J, 3) = 0.0d0
      END IF
    END DO
  END DO
  CALL DTRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        AD(I, J) = WORK(I, J, 2)
      ELSE
        AD(I, J) = WORK(I, J, 3)
      END IF
    END DO
  END DO

END SUBROUTINE DGETRF_D
