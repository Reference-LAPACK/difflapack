!  DGETRI_B: Reverse mode for Y = inv(A) w.r.t. factorized input (packed LU).
!
!  Contract (composition-ready):
!    - On entry A holds LU factors from DGETRF and IPIV is supplied (fixed pivots).
!    - ADB is the cotangent on Y = inv(original A) (Frobenius inner product).
!    - This routine calls LAPACK DGETRI to form Y, then returns cotangents on the
!      packed LU factor storage (strict lower = L without unit diagonal, upper = U).
!
!  Steps:
!    1) Form Y = inv(A) by calling DGETRI (overwrites A).
!    2) Abar = -Y^T * Ybar * Y^T.
!    3) With P*A = L*U, dA = P^{-1}(dL*U + L*dU) at fixed pivots, so
!         C := P * Abar satisfies <Abar, dA> = <C, dL*U + L*dU>.
!       Hence:
!         Lbar = tril_strict( C * U^T )
!         Ubar = triu( L^T * C )
!  Require LWORK >= MAX(1,N) for DGETRI (same as LAPACK).
!  =====================================================================
SUBROUTINE DGETRI_B(N, A, ADB, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: ADB(LDA, *)
  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: Y(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: WTMP(:, :), ABAR(:, :), C(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: L(:, :), U(:, :), LUT(:, :)
  INTEGER, ALLOCATABLE :: PIV(:)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: DGEMM, DGETRI

  INTEGER :: I, J

  INFO = 0
  IF (N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF
  IF (LWORK < MAX(1, N)) THEN
    INFO = -7
    RETURN
  END IF

  ALLOCATE(AFAC(LDA, N), Y(LDA, N))
  ALLOCATE(WTMP(LDA, N), ABAR(LDA, N), C(LDA, N))
  ALLOCATE(L(LDA, N), U(LDA, N), LUT(LDA, N))
  ALLOCATE(PIV(N))

  DO J = 1, N
    DO I = 1, N
      AFAC(I, J) = A(I, J)
    END DO
  END DO
  CALL GETRIB_IPIV_TO_PERM(N, IPIV, PIV)
  CALL GETRIB_BUILD_LU(N, AFAC, LDA, L, LDA, U, LDA)

  CALL DGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, Y, WTMP, ABAR, C, L, U, LUT, PIV)
    RETURN
  END IF
  DO J = 1, N
    DO I = 1, N
      Y(I, J) = A(I, J)
    END DO
  END DO

  ! ABAR = -Y^T * YBAR * Y^T
  CALL DGEMM('T', 'N', N, N, N, ONE, Y, LDA, ADB, LDA, ZERO, WTMP, LDA)
  CALL DGEMM('N', 'T', N, N, N, MONE, WTMP, LDA, Y, LDA, ZERO, ABAR, LDA)

  ! C = P * ABAR (row permutation)
  CALL GETRIB_APPLY_PERM_ROWS(N, ABAR, LDA, PIV, C, LDA)

  ! Lbar = tril_strict(C * U^T), Ubar = triu(L^T * C)
  CALL DGEMM('N', 'T', N, N, N, ONE, C, LDA, U, LDA, ZERO, WTMP, LDA)
  CALL DGEMM('T', 'N', N, N, N, ONE, L, LDA, C, LDA, ZERO, LUT, LDA)

  CALL GETRIB_PACK_LU_BAR(N, WTMP, LDA, LUT, LDA, ADB, LDA)

  DEALLOCATE(AFAC, Y, WTMP, ABAR, C, L, U, LUT, PIV)

CONTAINS

  SUBROUTINE GETRIB_IPIV_TO_PERM(NN, IPV, PV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER, INTENT(OUT) :: PV(NN)
    INTEGER :: I, K, J, T
    DO I = 1, NN
      PV(I) = I
    END DO
    DO K = 1, NN
      J = IPV(K)
      IF (J /= K) THEN
        T = PV(K)
        PV(K) = PV(J)
        PV(J) = T
      END IF
    END DO
  END SUBROUTINE GETRIB_IPIV_TO_PERM

  SUBROUTINE GETRIB_APPLY_PERM_ROWS(NN, X, LDX, PV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO, PV(NN)
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(PV(I), J)
      END DO
    END DO
  END SUBROUTINE GETRIB_APPLY_PERM_ROWS

  SUBROUTINE GETRIB_BUILD_LU(NN, AF, LDAF, LOUT, LDL, UOUT, LDU)
    INTEGER, INTENT(IN) :: NN, LDAF, LDL, LDU
    DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: LOUT(LDL, *), UOUT(LDU, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        LOUT(I, J) = 0.0d0
        UOUT(I, J) = 0.0d0
      END DO
    END DO
    DO J = 1, NN
      DO I = 1, NN
        IF (I > J) THEN
          LOUT(I, J) = AF(I, J)
        ELSEIF (I == J) THEN
          LOUT(I, J) = 1.0d0
          UOUT(I, J) = AF(I, J)
        ELSE
          UOUT(I, J) = AF(I, J)
        END IF
      END DO
    END DO
  END SUBROUTINE GETRIB_BUILD_LU

  SUBROUTINE GETRIB_PACK_LU_BAR(NN, LBAR, LDL, UBAR, LDU, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDL, LDU, LDO
    DOUBLE PRECISION, INTENT(IN) :: LBAR(LDL, *), UBAR(LDU, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        IF (I > J) THEN
          OUT(I, J) = LBAR(I, J)
        ELSE
          OUT(I, J) = UBAR(I, J)
        END IF
      END DO
    END DO
  END SUBROUTINE GETRIB_PACK_LU_BAR

END SUBROUTINE DGETRI_B
