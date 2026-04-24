!  DGETRI_D: Forward-mode tangent for DGETRI (inverse from LU factors).
!
!  Primal (LAPACK): DGETRI assumes A already holds DGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal DGETRF call).
!  Derivative contract (composition-ready):
!    - On entry A holds LU factors from DGETRF and IPIV from that factorization.
!    - AD is the tangent of the packed LU factors (strict lower = dL, upper = dU).
!    - Pivots are treated as fixed (discrete).
!
!  We reconstruct dA from (L,U) and (dL,dU) at frozen pivots:
!    P*A = L*U  =>  dA = P^{-1}(dL*U + L*dU).
!  Then apply the inverse rule: d(inv(A)) = -inv(A) dA inv(A).
!
!  On exit A holds inv(A) and AD holds d(inv(A)).
!
!  WORK, LWORK are passed to DGETRI (LAPACK workspace). Require LWORK >= MAX(1,N).
!  Local scratch is used for GEMM.
!  =====================================================================
SUBROUTINE DGETRI_D(N, A, AD, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: AD(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :), DAFAC(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: L(:, :), U(:, :), DL(:, :), DU(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: C(:, :), DA(:, :), WTMP(:, :)
  INTEGER, ALLOCATABLE :: PIV(:), INV(:)

  INTEGER :: I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: DGETRI, DGEMM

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

  ALLOCATE(AFAC(LDA, N), DAFAC(LDA, N))
  ALLOCATE(L(LDA, N), U(LDA, N), DL(LDA, N), DU(LDA, N))
  ALLOCATE(C(LDA, N), DA(LDA, N), WTMP(LDA, N))
  ALLOCATE(PIV(N), INV(N))

  DO J = 1, N
    DO I = 1, N
      AFAC(I, J) = A(I, J)
      DAFAC(I, J) = AD(I, J)
    END DO
  END DO

  CALL GETRI_IPIV_TO_PERM(N, IPIV, PIV)
  CALL GETRI_INVERT_PERM(N, PIV, INV)

  CALL GETRI_BUILD_LU(N, AFAC, LDA, L, LDA, U, LDA)
  CALL GETRI_BUILD_DLU(N, DAFAC, LDA, DL, LDA, DU, LDA)

  CALL DGEMM('N', 'N', N, N, N, ONE, DL, LDA, U, LDA, ZERO, C, LDA)
  CALL DGEMM('N', 'N', N, N, N, ONE, L, LDA, DU, LDA, ONE, C, LDA)

  CALL GETRI_APPLY_INVPERM_ROWS(N, C, LDA, INV, DA, LDA)

  CALL DGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, DAFAC, L, U, DL, DU, C, DA, WTMP, PIV, INV)
    RETURN
  END IF

  CALL DGEMM('N', 'N', N, N, N, MONE, A, LDA, DA, LDA, ZERO, WTMP, LDA)
  CALL DGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, AD, LDA)

  DEALLOCATE(AFAC, DAFAC, L, U, DL, DU, C, DA, WTMP, PIV, INV)

CONTAINS

  SUBROUTINE GETRI_IPIV_TO_PERM(NN, IPV, PV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER, INTENT(OUT) :: PV(NN)
    INTEGER :: I, K, J
    DO I = 1, NN
      PV(I) = I
    END DO
    DO K = 1, NN
      J = IPV(K)
      IF (J /= K) THEN
        I = PV(K)
        PV(K) = PV(J)
        PV(J) = I
      END IF
    END DO
  END SUBROUTINE GETRI_IPIV_TO_PERM

  SUBROUTINE GETRI_INVERT_PERM(NN, PV, INVV)
    INTEGER, INTENT(IN) :: NN, PV(NN)
    INTEGER, INTENT(OUT) :: INVV(NN)
    INTEGER :: I
    DO I = 1, NN
      INVV(PV(I)) = I
    END DO
  END SUBROUTINE GETRI_INVERT_PERM

  SUBROUTINE GETRI_APPLY_INVPERM_ROWS(NN, X, LDX, INVV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO, INVV(NN)
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(INVV(I), J)
      END DO
    END DO
  END SUBROUTINE GETRI_APPLY_INVPERM_ROWS

  SUBROUTINE GETRI_BUILD_LU(NN, AF, LDAF, LOUT, LDL, UOUT, LDU)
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
  END SUBROUTINE GETRI_BUILD_LU

  SUBROUTINE GETRI_BUILD_DLU(NN, DF, LDAD, DLOUT, LDL, DUOUT, LDU)
    INTEGER, INTENT(IN) :: NN, LDAD, LDL, LDU
    DOUBLE PRECISION, INTENT(IN) :: DF(LDAD, *)
    DOUBLE PRECISION, INTENT(OUT) :: DLOUT(LDL, *), DUOUT(LDU, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        DLOUT(I, J) = 0.0d0
        DUOUT(I, J) = 0.0d0
      END DO
    END DO
    DO J = 1, NN
      DO I = 1, NN
        IF (I > J) THEN
          DLOUT(I, J) = DF(I, J)
        ELSEIF (I <= J) THEN
          DUOUT(I, J) = DF(I, J)
        END IF
      END DO
    END DO
  END SUBROUTINE GETRI_BUILD_DLU

END SUBROUTINE DGETRI_D
