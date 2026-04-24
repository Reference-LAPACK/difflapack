!  DGETRI_DV: Vector forward mode for DGETRI (multiple dA directions).
!
!  Primal (LAPACK): DGETRI assumes A already holds DGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal DGETRF call).
!
!  Derivative contract (composition-ready):
!    - On entry A holds LU factors from DGETRF and IPIV from that factorization.
!    - ad(idir, :, :) is the tangent of the packed LU factors for that direction.
!    - Pivots are treated as fixed (discrete).
!
!  For each idir:
!    dA = P^{-1}(dL*U + L*dU)
!    d(inv) = -inv * dA * inv.
!
!  AD, DASAVE, WTMP carry a third dimension NDIR.
!  Workspace: same as DGETRI — LWORK >= MAX(1,N), or LWORK = -1 for a query
!  (optimal size in WORK(1); no inverse or tangents are applied on that path).
!  =====================================================================
SUBROUTINE DGETRI_DV(N, A, AD, LDA, IPIV, WORK, LWORK, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: ad(NDIR, LDA, N)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: L(:, :), U(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: DL(:, :), DU(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: C(:, :), DA(:, :), WTMP(:, :)
  INTEGER, ALLOCATABLE :: PIV(:), INV(:)

  INTEGER :: IDIR, I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0
  DOUBLE PRECISION, ALLOCATABLE :: AD_DIR(:, :), AD_OUT(:, :)

  EXTERNAL :: DGETRI, DGEMM

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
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

  ALLOCATE(AFAC(LDA, N))
  ALLOCATE(L(LDA, N), U(LDA, N))
  ALLOCATE(DL(LDA, N), DU(LDA, N))
  ALLOCATE(C(LDA, N), DA(LDA, N), WTMP(LDA, N))
  ALLOCATE(PIV(N), INV(N))
  ALLOCATE(AD_DIR(LDA, N), AD_OUT(LDA, N))

  DO J = 1, N
    DO I = 1, N
      AFAC(I, J) = A(I, J)
    END DO
  END DO
  CALL GETRIDV_IPIV_TO_PERM(N, IPIV, PIV)
  CALL GETRIDV_INVERT_PERM(N, PIV, INV)
  CALL GETRIDV_BUILD_LU(N, AFAC, LDA, L, LDA, U, LDA)

  CALL DGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, L, U, DL, DU, C, DA, WTMP, PIV, INV)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(AFAC, L, U, DL, DU, C, DA, WTMP, PIV, INV, AD_DIR, AD_OUT)
    RETURN
  END IF

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        AD_DIR(I, J) = AD(IDIR, I, J)
      END DO
    END DO
    CALL GETRIDV_BUILD_DLU(N, AD_DIR, LDA, DL, LDA, DU, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, DL, LDA, U, LDA, ZERO, C, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, L, LDA, DU, LDA, ONE, C, LDA)
    CALL GETRIDV_APPLY_INVPERM_ROWS(N, C, LDA, INV, DA, LDA)

    CALL DGEMM('N', 'N', N, N, N, MONE, A, LDA, DA, LDA, ZERO, WTMP, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, AD_OUT, LDA)
    DO J = 1, N
      DO I = 1, N
        AD(IDIR, I, J) = AD_OUT(I, J)
      END DO
    END DO
  END DO

  DEALLOCATE(AFAC, L, U, DL, DU, C, DA, WTMP, PIV, INV, AD_DIR, AD_OUT)

CONTAINS

  SUBROUTINE GETRIDV_IPIV_TO_PERM(NN, IPV, PV)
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
  END SUBROUTINE GETRIDV_IPIV_TO_PERM

  SUBROUTINE GETRIDV_INVERT_PERM(NN, PV, INVV)
    INTEGER, INTENT(IN) :: NN, PV(NN)
    INTEGER, INTENT(OUT) :: INVV(NN)
    INTEGER :: I
    DO I = 1, NN
      INVV(PV(I)) = I
    END DO
  END SUBROUTINE GETRIDV_INVERT_PERM

  SUBROUTINE GETRIDV_APPLY_INVPERM_ROWS(NN, X, LDX, INVV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO, INVV(NN)
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(INVV(I), J)
      END DO
    END DO
  END SUBROUTINE GETRIDV_APPLY_INVPERM_ROWS

  SUBROUTINE GETRIDV_BUILD_LU(NN, AF, LDAF, LOUT, LDL, UOUT, LDU)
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
  END SUBROUTINE GETRIDV_BUILD_LU

  SUBROUTINE GETRIDV_BUILD_DLU(NN, DF, LDAD, DLOUT, LDL, DUOUT, LDU)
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
  END SUBROUTINE GETRIDV_BUILD_DLU

END SUBROUTINE DGETRI_DV
