!  DGETRF_B: Reverse mode (adjoint) for square DGETRF after a successful factorization.
!
!  With A = P L U (LAPACK DGETRF), cotangents L_bar and U_bar packed like the factors,
!  the pullback (real case) is
!    F_bar = tril_-(L^T L_bar) + triu(U_bar U^T),
!    A_bar = P ( L^{-T} F_bar U^{-T} ),
!  again with fixed pivots; see Seth Axen (2021), square LU pullback.
!
!  DGEMM must use the true factors: unit-lower L (ones on the diagonal) and upper U,
!  not the packed LU array (whose diagonal stores U, not L).
!
!  On entry A holds L and U; ADB holds the incoming cotangent on the packed factors.
!  On exit ADB is the cotangent on the original matrix A before factorization.
!
!  WORK must be dimension (LDA, N, 4).
!  =====================================================================
SUBROUTINE DGETRF_B(M, N, A, ADB, LDA, IPIV, INFO, WORK)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: M, N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: ADB(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(LDA, N, 4)

  INTEGER :: I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

  EXTERNAL :: DLASWP, DGEMM, DTRSM

  INFO = 0
  IF (M < 0 .OR. N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (M /= N) THEN
    INFO = -2
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        WORK(I, J, 1) = ADB(I, J)
      ELSE
        WORK(I, J, 1) = 0.0d0
      END IF
      IF (I <= J) THEN
        WORK(I, J, 2) = ADB(I, J)
      ELSE
        WORK(I, J, 2) = 0.0d0
      END IF
    END DO
  END DO

  DO J = 1, N
    DO I = 1, N
      IF (I > J) THEN
        WORK(I, J, 4) = A(I, J)
      ELSE IF (I == J) THEN
        WORK(I, J, 4) = 1.0d0
      ELSE
        WORK(I, J, 4) = 0.0d0
      END IF
    END DO
  END DO

  CALL DGEMM('T', 'N', N, N, N, ONE, WORK(1, 1, 4), LDA, WORK(1, 1, 1), LDA, 0.0d0, &
       WORK(1, 1, 3), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I <= J) THEN
        WORK(I, J, 4) = A(I, J)
      ELSE
        WORK(I, J, 4) = 0.0d0
      END IF
    END DO
  END DO

  CALL DGEMM('N', 'T', N, N, N, ONE, WORK(1, 1, 2), LDA, WORK(1, 1, 4), LDA, 0.0d0, &
       WORK(1, 1, 1), LDA)

  DO J = 1, N
    DO I = 1, N
      IF (I <= J) WORK(I, J, 3) = WORK(I, J, 1)
    END DO
  END DO

  CALL DTRSM('L', 'L', 'T', 'U', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)
  CALL DTRSM('R', 'U', 'T', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)
  CALL DLASWP(N, WORK(1, 1, 3), LDA, 1, N, IPIV, -1)

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = WORK(I, J, 3)
    END DO
  END DO

END SUBROUTINE DGETRF_B
