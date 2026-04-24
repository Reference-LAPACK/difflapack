!  DSYTRI_DV: Vector forward-mode tangent for DSYTRI (symmetric indefinite inverse).
!
!  Tangent of the LAPACK routine DSYTRI w.r.t. its factorized input (vector mode).
!  On entry A holds DSYTRF factors and IPIV; AD holds tangents of those factors.
!  Pivots are treated as fixed (discrete); 2x2 blocks are not supported here.
!  We reconstruct dA per direction from (L,D) and (dL,dD) and then apply
!    d(A^{-1}) = -A^{-1} dA A^{-1}.
!
!  ad(NDIR, LDA, N), DASAVE(LDA,N,NDIR), WFULL(LDA,N), WTMP(LDA,N), WORK(N).
!  =====================================================================
SUBROUTINE DSYTRI_DV(UPLO, N, A, AD, LDA, IPIV, WORK, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: ad(NDIR, LDA, N)
  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :), WFULL(:, :), WTMP(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: LFULL(:, :), DBPERM(:, :), DAFULL(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: TMP(:, :), D(:), DD(:)
  INTEGER, ALLOCATABLE :: PIV(:), PINV(:)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)

  INTEGER :: IDIR, I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0
  DOUBLE PRECISION, ALLOCATABLE :: AD_DIR(:, :)

  EXTERNAL :: DSYTRI, DGEMM

  INFO = 0
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -1
    RETURN
  END IF
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (LDA < MAX(1, N)) THEN
    INFO = -5
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -9
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(AFAC(LDA, N), WFULL(LDA, N), WTMP(LDA, N))
  CALL SYTRIDV_COPY(N, A, LDA, AFAC, LDA)
  ALLOCATE(LFULL(LDA, N), DBPERM(LDA, N), DAFULL(LDA, N))
  ALLOCATE(TMP(LDA, N), D(N), DD(N))
  ALLOCATE(PIV(N), PINV(N))
  CALL DSYTRI(UPLO, N, A, LDA, IPIV, WORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, WFULL, WTMP, LFULL, DBPERM, DAFULL, TMP, D, DD, PIV, PINV)
    RETURN
  END IF

  CALL SYTRIDV_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)

  CALL SYTRIDV_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  CALL SYTRIDV_INVERT_PERM(N, PIV, PINV)
  CALL SYTRIDV_BUILD_UNIT_TRI(UPLO, N, AFAC, LDA, LFULL, LDA)
  CALL SYTRIDV_EXTRACT_D(N, AFAC, LDA, D)

  ALLOCATE(AD_DIR(LDA, N))
  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        AD_DIR(I, J) = ad(IDIR, I, J)
      END DO
    END DO
    CALL SYTRIDV_BUILD_STRICT_TRI(UPLO, N, AD_DIR, LDA, TMP, LDA)
    CALL SYTRIDV_EXTRACT_D(N, AD_DIR, LDA, DD)
    CALL SYTRIDV_DBDLDT(UPLO, N, LFULL, LDA, D, TMP, LDA, DD, DBPERM, LDA, WTMP, LDA)
    CALL APPLY_PERM_SYM(N, DBPERM, LDA, PINV, DAFULL, LDA)

    CALL DGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, DAFULL, LDA, ZERO, WTMP, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, AD_DIR, LDA)
    CALL SYTRIDV_SYM_FULL(N, AD_DIR, LDA, WTMP, LDA)
    CALL SYTRIDV_COPY(N, WTMP, LDA, AD_DIR, LDA)
    DO J = 1, N
      DO I = 1, N
        ad(IDIR, I, J) = AD_DIR(I, J)
      END DO
    END DO
  END DO

  DEALLOCATE(AFAC, WFULL, WTMP, LFULL, DBPERM, DAFULL, TMP, D, DD, PIV, PINV, AD_DIR)

CONTAINS

  SUBROUTINE SYTRIDV_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE SYTRIDV_COPY

  SUBROUTINE SYTRIDV_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAA, LDAF
    DOUBLE PRECISION, INTENT(IN) :: ASYM(LDAA, *)
    DOUBLE PRECISION, INTENT(OUT) :: AFULL(LDAF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = ASYM(JJ, II)
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = ASYM(JJ, II)
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIDV_SYM_TO_FULL

  SUBROUTINE SYTRIDV_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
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
  END SUBROUTINE SYTRIDV_TRI_TO_FULL

  SUBROUTINE SYTRIDV_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE SYTRIDV_SYM_FULL

  SUBROUTINE SYTRIDV_EXTRACT_D(NN, AF, LDAF, DV)
    INTEGER, INTENT(IN) :: NN, LDAF
    DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: DV(NN)
    INTEGER :: I
    DO I = 1, NN
      DV(I) = AF(I, I)
    END DO
  END SUBROUTINE SYTRIDV_EXTRACT_D

  SUBROUTINE SYTRIDV_BUILD_UNIT_TRI(UP, NN, AF, LDAF, LF, LDL)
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
  END SUBROUTINE SYTRIDV_BUILD_UNIT_TRI

  SUBROUTINE SYTRIDV_BUILD_STRICT_TRI(UP, NN, AF, LDAF, LF, LDL)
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
        DO I = J + 1, NN
          LF(I, J) = AF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        DO I = 1, J - 1
          LF(I, J) = AF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRIDV_BUILD_STRICT_TRI

  SUBROUTINE SYTRIDV_DBDLDT(UP, NN, L, LDL, DV, DL, LDDL, DDV, DB, LDB, WRK, LDW)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDL, LDDL, LDB, LDW
    DOUBLE PRECISION, INTENT(IN) :: L(LDL, *), DV(NN), DL(LDDL, *), DDV(NN)
    DOUBLE PRECISION, INTENT(OUT) :: DB(LDB, *), WRK(LDW, *)
    INTEGER :: I, J
    DOUBLE PRECISION, ALLOCATABLE :: LD(:, :), LDD(:, :), LDI(:, :)
    EXTERNAL :: DGEMM
    ALLOCATE(LD(LDW, NN), LDD(LDW, NN), LDI(LDW, NN))

    DO J = 1, NN
      DO I = 1, NN
        LD(I, J) = L(I, J) * DV(J)
        LDD(I, J) = L(I, J) * DDV(J)
        LDI(I, J) = DL(I, J) * DV(J)
      END DO
    END DO

    CALL DGEMM('N', 'T', NN, NN, NN, 1.0d0, LDI, LDW, L, LDL, 0.0d0, DB, LDB)
    CALL DGEMM('N', 'T', NN, NN, NN, 1.0d0, LDD, LDW, L, LDL, 1.0d0, DB, LDB)
    CALL DGEMM('N', 'T', NN, NN, NN, 1.0d0, LD, LDW, DL, LDDL, 1.0d0, DB, LDB)

    DEALLOCATE(LD, LDD, LDI)
  END SUBROUTINE SYTRIDV_DBDLDT

  SUBROUTINE SYTRIDV_INVERT_PERM(NN, PV, PINV)
    INTEGER, INTENT(IN) :: NN, PV(NN)
    INTEGER, INTENT(OUT) :: PINV(NN)
    INTEGER :: I
    DO I = 1, NN
      PINV(PV(I)) = I
    END DO
  END SUBROUTINE SYTRIDV_INVERT_PERM

  SUBROUTINE SYTRIDV_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE SYTRIDV_IPIV_TO_PERM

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

END SUBROUTINE DSYTRI_DV
