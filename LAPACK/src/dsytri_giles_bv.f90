!  DSYTRI_BV: Vector reverse-mode (adjoint) for DSYTRI w.r.t. factorized input.
!
!  Contract:
!    - On entry A holds DSYTRF factors and IPIV from DSYTRF.
!    - adb(idir, :, :) holds cotangent on inv(A) (triangle per UPLO) for each direction.
!    - On exit A is overwritten by inv(A); adb(idir, :, :) is cotangent on factor storage.
!    - 2x2 pivots are not supported.
!  =====================================================================
SUBROUTINE DSYTRI_BV(UPLO, N, A, ADB, LDA, IPIV, WORK, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: adb(NDIR, LDA, N)

  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: AINV(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: WBAR(:, :), WTMP(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: ABAR(:, :), BBAR(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: LFULL(:, :), LD(:, :), LBAR(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: TMP(:, :), T(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: D(:), DBAR(:)
  INTEGER, ALLOCATABLE :: PIV(:)
  INTEGER :: IDIR, K, I, J
  DOUBLE PRECISION, ALLOCATABLE :: ADB_DIR(:, :)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: DGEMM, DSYTRI

  INFO = 0
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -9
    RETURN
  END IF
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  DO K = 1, N
    IF (IPIV(K) <= 0) THEN
      INFO = -303
      RETURN
    END IF
  END DO

  ALLOCATE(AFAC(LDA, N))
  CALL SYTRIBV_COPY(N, A, LDA, AFAC, LDA)

  CALL DSYTRI(UPLO, N, A, LDA, IPIV, WORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC)
    RETURN
  END IF

  ALLOCATE(AINV(LDA, N), WBAR(LDA, N), WTMP(LDA, N))
  ALLOCATE(ABAR(LDA, N), BBAR(LDA, N))
  ALLOCATE(LFULL(LDA, N), LD(LDA, N), LBAR(LDA, N))
  ALLOCATE(TMP(LDA, N), T(LDA, N))
  ALLOCATE(D(N), DBAR(N))
  ALLOCATE(PIV(N))
  ALLOCATE(ADB_DIR(LDA, N))

  CALL SYTRIBV_TRI_TO_FULL(UPLO, N, A, LDA, AINV, LDA)
  CALL SYTRIBV_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  CALL SYTRIBV_BUILD_UNIT_TRI(UPLO, N, AFAC, LDA, LFULL, LDA)
  CALL SYTRIBV_EXTRACT_D(N, AFAC, LDA, D)
  CALL SYTRIBV_SCALE_COLS(N, LFULL, LDA, D, LD, LDA)

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        ADB_DIR(I, J) = adb(IDIR, I, J)
      END DO
    END DO
    CALL SYTRIBV_TRI_TO_FULL(UPLO, N, ADB_DIR, LDA, WBAR, LDA)

    CALL DGEMM('N', 'N', N, N, N, ONE, WBAR, LDA, AINV, LDA, ZERO, WTMP, LDA)
    CALL DGEMM('N', 'N', N, N, N, MONE, AINV, LDA, WTMP, LDA, ZERO, ABAR, LDA)
    CALL SYTRIBV_SYM_FULL(N, ABAR, LDA, WTMP, LDA)
    CALL SYTRIBV_COPY(N, WTMP, LDA, ABAR, LDA)

    CALL APPLY_PERM_SYM(N, ABAR, LDA, PIV, BBAR, LDA)

    CALL DGEMM('N', 'N', N, N, N, 2.0d0, BBAR, LDA, LD, LDA, ZERO, LBAR, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, BBAR, LDA, LFULL, LDA, ZERO, TMP, LDA)
    CALL DGEMM('T', 'N', N, N, N, ONE, LFULL, LDA, TMP, LDA, ZERO, T, LDA)
    DO K = 1, N
      DBAR(K) = T(K, K)
    END DO

    CALL SYTRIBV_PACK_FACTOR_BAR(UPLO, N, LBAR, LDA, DBAR, ADB_DIR, LDA)
    DO J = 1, N
      DO I = 1, N
        adb(IDIR, I, J) = ADB_DIR(I, J)
      END DO
    END DO
  END DO

  DEALLOCATE(AFAC, AINV, WBAR, WTMP, ABAR, BBAR, LFULL, LD, LBAR, TMP, T, D, DBAR, PIV, ADB_DIR)

CONTAINS

  SUBROUTINE SYTRIBV_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE SYTRIBV_COPY

  SUBROUTINE SYTRIBV_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    DOUBLE PRECISION, INTENT(IN) :: TRI(LDT, *)
    DOUBLE PRECISION, INTENT(OUT) :: FULL(LDF, *)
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
  END SUBROUTINE SYTRIBV_TRI_TO_FULL

  SUBROUTINE SYTRIBV_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE SYTRIBV_SYM_FULL

  SUBROUTINE SYTRIBV_EXTRACT_D(NN, AF, LDAF, DV)
    INTEGER, INTENT(IN) :: NN, LDAF
    DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: DV(NN)
    INTEGER :: I
    DO I = 1, NN
      DV(I) = AF(I, I)
    END DO
  END SUBROUTINE SYTRIBV_EXTRACT_D

  SUBROUTINE SYTRIBV_BUILD_UNIT_TRI(UP, NN, AF, LDAF, LF, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDL
    DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: LF(LDL, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        LF(I, J) = 0.0d0
      END DO
    END DO
    IF (ISLOW) THEN
      DO J = 1, NN
        LF(J, J) = 1.0d0
        DO I = J + 1, NN
          LF(I, J) = AF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        LF(J, J) = 1.0d0
        DO I = 1, J - 1
          LF(I, J) = AF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIBV_BUILD_UNIT_TRI

  SUBROUTINE SYTRIBV_SCALE_COLS(NN, X, LDX, DV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *), DV(NN)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(I, J) * DV(J)
      END DO
    END DO
  END SUBROUTINE SYTRIBV_SCALE_COLS

  SUBROUTINE SYTRIBV_PACK_FACTOR_BAR(UP, NN, LBARF, LDL, DBARF, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDL, LDO
    DOUBLE PRECISION, INTENT(IN) :: LBARF(LDL, *), DBARF(NN)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = 0.0d0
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
  END SUBROUTINE SYTRIBV_PACK_FACTOR_BAR

  SUBROUTINE SYTRIBV_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE SYTRIBV_IPIV_TO_PERM

  SUBROUTINE APPLY_PERM_SYM(NN, SIN, LDS, PV, SOUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDS, LDO, PV(NN)
    DOUBLE PRECISION, INTENT(IN) :: SIN(LDS, *)
    DOUBLE PRECISION, INTENT(OUT) :: SOUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        SOUT(II, JJ) = SIN(PV(II), PV(JJ))
      END DO
    END DO
  END SUBROUTINE APPLY_PERM_SYM

END SUBROUTINE DSYTRI_BV
