!  CSYTRI_B: Reverse-mode (adjoint) for CSYTRI w.r.t. its factorized input.
!
!  Contract:
!    - On entry A holds CSYTRF factors (triangle per UPLO) and IPIV from CSYTRF.
!    - ADB holds cotangent on inv(A) in the triangle per UPLO.
!    - Pivots are treated as fixed (discrete); 2x2 blocks are not supported.
!    - This wrapper calls CSYTRI to form inv(A) from the provided factors, then computes
!      the adjoint w.r.t. the factor storage (strict triangle + diagonal D).
!
!  Rule:
!    A_bar = -Ainv * Ainv_bar * Ainv (symmetrized)
!  Then map A_bar -> B_bar = P*A_bar*P^T, and for B = L D L^T (or U D U^T):
!    D_bar = diag(L^T * B_bar * L)
!    L_bar = 2 * B_bar * L * D   (strict part only; diag fixed)
!
!  On exit A is overwritten by inv(A); ADB is cotangent on factor storage (triangle).
!  =====================================================================
SUBROUTINE CSYTRI_B(UPLO, N, A, ADB, LDA, IPIV, WORK, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(INOUT) :: WORK(*)
  COMPLEX, INTENT(INOUT) :: A(LDA, *)
  COMPLEX, INTENT(INOUT) :: ADB(LDA, *)
  COMPLEX, ALLOCATABLE :: AFAC(:, :)
  COMPLEX, ALLOCATABLE :: WFULL(:, :), WBAR(:, :), WTMP(:, :)
  COMPLEX, ALLOCATABLE :: ABAR(:, :), BBAR(:, :)
  COMPLEX, ALLOCATABLE :: LFULL(:, :), LD(:, :), LBAR(:, :)
  COMPLEX, ALLOCATABLE :: TMP(:, :), T(:, :)
  COMPLEX, ALLOCATABLE :: D(:), DBAR(:)
  INTEGER, ALLOCATABLE :: PIV(:)
  INTEGER :: K

  COMPLEX, PARAMETER :: ONE = 1.0e0, MONE = -1.0e0, ZERO = 0.0e0

  EXTERNAL :: CGEMM, CSYTRI

  INFO = 0
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(AFAC(LDA, N))
  CALL SYTRIB_COPY(N, A, LDA, AFAC, LDA)

  ! Form inv(A) from factors (overwrites A).
  CALL CSYTRI(UPLO, N, A, LDA, IPIV, WORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC)
    RETURN
  END IF

  ALLOCATE(WFULL(LDA, N), WBAR(LDA, N), WTMP(LDA, N))
  ALLOCATE(ABAR(LDA, N), BBAR(LDA, N))
  ALLOCATE(LFULL(LDA, N), LD(LDA, N), LBAR(LDA, N))
  ALLOCATE(TMP(LDA, N), T(LDA, N))
  ALLOCATE(D(N), DBAR(N))
  ALLOCATE(PIV(N))

  CALL SYTRIB_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)
  CALL SYTRIB_TRI_TO_FULL(UPLO, N, ADB, LDA, WBAR, LDA)

  CALL CGEMM('N', 'N', N, N, N, ONE, WBAR, LDA, WFULL, LDA, ZERO, WTMP, LDA)
  CALL CGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, WTMP, LDA, ZERO, ABAR, LDA)

  CALL SYTRIB_SYM_FULL(N, ABAR, LDA, WTMP, LDA)
  CALL SYTRIB_COPY(N, WTMP, LDA, ABAR, LDA)

  DO K = 1, N
    IF (IPIV(K) <= 0) THEN
      INFO = -303
      DEALLOCATE(AFAC, WFULL, WBAR, WTMP, ABAR, BBAR, LFULL, LD, LBAR, TMP, T, D, DBAR, PIV)
      RETURN
    END IF
  END DO

  CALL SYTRIB_IPIV_TO_PERM(UPLO, N, IPIV, PIV)

  ! BBAR = P * ABAR * P^T
  CALL APPLY_PERM_SYM(N, ABAR, LDA, PIV, BBAR, LDA)

  CALL SYTRIB_BUILD_UNIT_TRI(UPLO, N, AFAC, LDA, LFULL, LDA)
  CALL SYTRIB_EXTRACT_D(N, AFAC, LDA, D)

  ! LD = L*D (scale columns)
  CALL SYTRIB_SCALE_COLS(N, LFULL, LDA, D, LD, LDA)

  ! LBAR = 2 * BBAR * LD
  CALL CGEMM('N', 'N', N, N, N, (2.0e0, 0.0e0), BBAR, LDA, LD, LDA, ZERO, LBAR, LDA)

  ! T = L^T * BBAR * L
  CALL CGEMM('N', 'N', N, N, N, ONE, BBAR, LDA, LFULL, LDA, ZERO, TMP, LDA)
  CALL CGEMM('T', 'N', N, N, N, ONE, LFULL, LDA, TMP, LDA, ZERO, T, LDA)
  DO K = 1, N
    DBAR(K) = T(K, K)
  END DO

  ! Pack factor cotangent into ADB (strict triangle + diagonal)
  CALL SYTRIB_PACK_FACTOR_BAR(UPLO, N, LBAR, LDA, DBAR, ADB, LDA)

  DEALLOCATE(AFAC, WFULL, WBAR, WTMP, ABAR, BBAR, LFULL, LD, LBAR, TMP, T, D, DBAR, PIV)

CONTAINS

  SUBROUTINE SYTRIB_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX, INTENT(IN) :: X(LDX, *)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE SYTRIB_COPY

  SUBROUTINE SYTRIB_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    COMPLEX, INTENT(IN) :: TRI(LDT, *)
    COMPLEX, INTENT(OUT) :: FULL(LDF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = TRI(JJ, II)
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = TRI(JJ, II)
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIB_TRI_TO_FULL

  SUBROUTINE SYTRIB_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX, INTENT(IN) :: X(LDX, *)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5e0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE SYTRIB_SYM_FULL

  SUBROUTINE SYTRIB_EXTRACT_D(NN, AF, LDAF, DV)
    INTEGER, INTENT(IN) :: NN, LDAF
    COMPLEX, INTENT(IN) :: AF(LDAF, *)
    COMPLEX, INTENT(OUT) :: DV(NN)
    INTEGER :: I
    DO I = 1, NN
      DV(I) = AF(I, I)
    END DO
  END SUBROUTINE SYTRIB_EXTRACT_D

  SUBROUTINE SYTRIB_BUILD_UNIT_TRI(UP, NN, AF, LDAF, LF, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDL
    COMPLEX, INTENT(IN) :: AF(LDAF, *)
    COMPLEX, INTENT(OUT) :: LF(LDL, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        LF(I, J) = 0.0e0
      END DO
    END DO
    IF (ISLOW) THEN
      DO J = 1, NN
        LF(J, J) = 1.0e0
        DO I = J + 1, NN
          LF(I, J) = AF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        LF(J, J) = 1.0e0
        DO I = 1, J - 1
          LF(I, J) = AF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIB_BUILD_UNIT_TRI

  SUBROUTINE SYTRIB_SCALE_COLS(NN, X, LDX, DV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX, INTENT(IN) :: X(LDX, *), DV(NN)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(I, J) * DV(J)
      END DO
    END DO
  END SUBROUTINE SYTRIB_SCALE_COLS

  SUBROUTINE SYTRIB_PACK_FACTOR_BAR(UP, NN, LBARF, LDL, DBARF, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDL, LDO
    COMPLEX, INTENT(IN) :: LBARF(LDL, *), DBARF(NN)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = 0.0e0
      END DO
    END DO
    DO I = 1, NN
      OUT(I, I) = DBARF(I)
    END DO
    IF (ISLOW) THEN
      DO J = 1, NN
        DO I = J + 1, NN
          OUT(I, J) = LBARF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        DO I = 1, J - 1
          OUT(I, J) = LBARF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIB_PACK_FACTOR_BAR

  SUBROUTINE SYTRIB_IPIV_TO_PERM(UP, NN, IPV, PV)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, IPV(NN)
    INTEGER, INTENT(OUT) :: PV(NN)
    LOGICAL :: LSLOC
    INTEGER :: II, VV, VP, IT
    DO II = 1, NN
      PV(II) = II
    END DO
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      II = 1
      DO WHILE (II <= NN)
        VV = IPV(II)
        IF (VV > 0) THEN
          IT = PV(II)
          PV(II) = PV(VV)
          PV(VV) = IT
          II = II + 1
        ELSE
          VP = -VV
          IT = PV(II + 1)
          PV(II + 1) = PV(VP)
          PV(VP) = IT
          II = II + 2
        END IF
      END DO
    ELSE
      II = NN
      DO WHILE (II >= 1)
        VV = IPV(II)
        IF (VV > 0) THEN
          IT = PV(II)
          PV(II) = PV(VV)
          PV(VV) = IT
          II = II - 1
        ELSE
          VP = -VV
          IT = PV(II - 1)
          PV(II - 1) = PV(VP)
          PV(VP) = IT
          II = II - 2
        END IF
      END DO
    END IF
  END SUBROUTINE SYTRIB_IPIV_TO_PERM

  SUBROUTINE APPLY_PERM_SYM(NN, SIN, LDS, PV, SOUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDS, LDO, PV(NN)
    COMPLEX, INTENT(IN) :: SIN(LDS, *)
    COMPLEX, INTENT(OUT) :: SOUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        SOUT(II, JJ) = SIN(PV(II), PV(JJ))
      END DO
    END DO
  END SUBROUTINE APPLY_PERM_SYM

END SUBROUTINE CSYTRI_B
