!  CGETRF_D: Forward-mode tangent for square CGETRF with fixed pivot sequence.
!
!  LAPACK factors A = P * L * U (CGETRF).  Differentiating P^T A = L U at fixed P gives
!    P^T dA = dL U + L dU.
!  With F = L^{-1} (P^T dA) U^{-1}, dL = L tril_-(F) and dU = triu(F) U (real case);
!  see Seth Axen, "Differentiating the LU decomposition" (2021), square case.
!
!  This routine calls CGETRF once, then overwrites AD with the tangent of the packed
!  LU factors in the same storage layout as CGETRF (strict lower = L, upper = U).
!
!  Square M = N only, with M, N >= 0 (same domain as reference *GETRF for that case;
!  N = 0 is a vacuous quick return).  Extend for general rectangular A separately if needed.
!
!  =====================================================================
SUBROUTINE CGETRF_D(M, N, A, AD, LDA, IPIV, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  COMPLEX, INTENT(INOUT) :: A(LDA, *)
  COMPLEX, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX :: WORK(LDA, N, 4)

  INTEGER :: I, J
  COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0)

  EXTERNAL :: CGETRF, CLASWP, CTRSM, CTRMM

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

  CALL CGETRF(M, N, A, LDA, IPIV, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  DO J = 1, N
    DO I = 1, N
      WORK(I, J, 1) = AD(I, J)
    END DO
  END DO

  CALL CLASWP(N, WORK(1, 1, 1), LDA, 1, N, IPIV, 1)
  CALL CTRSM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
  CALL CTRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        WORK(I, J, 2) = WORK(I, J, 1)
      ELSE
        WORK(I, J, 2) = (0.0e0, 0.0e0)
      END IF
    END DO
  END DO
  CALL CTRMM('L', 'L', 'N', 'U', N, N, ONE, A, LDA, WORK(1, 1, 2), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I <= J) THEN
        WORK(I, J, 3) = WORK(I, J, 1)
      ELSE
        WORK(I, J, 3) = (0.0e0, 0.0e0)
      END IF
    END DO
  END DO
  CALL CTRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        AD(I, J) = WORK(I, J, 2)
      ELSE
        AD(I, J) = WORK(I, J, 3)
      END IF
    END DO
  END DO

END SUBROUTINE CGETRF_D
