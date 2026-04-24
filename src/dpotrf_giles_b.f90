!  DPOTRF_B: Reverse-mode (adjoint) for DPOTRF (Cholesky), fixed UPLO.
!
!  With A = L L^T (lower) or A = U^T U (upper). Given factor-bar in ADB (packed triangle),
!  compute A_bar = sym( L^{-T} Phi^*(L^T L_bar) L^{-1} ) (lower) and analogously for upper.
!
!  On entry A holds the Cholesky factor (output of DPOTRF). ADB holds cotangent on that
!  packed-triangle factor. On exit ADB is the cotangent on the original symmetric matrix A,
!  returned as a full symmetric matrix (both triangles).
!
!  WORK must be dimension (LDA, N, 3).
!  =====================================================================
SUBROUTINE DPOTRF_B(UPLO, N, A, ADB, LDA, INFO, WORK)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: ADB(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(LDA, N, 3)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

  EXTERNAL :: DGEMM, DTRSM

  INFO = 0
  IF (N < 0) THEN
    INFO = -1
    RETURN
  END IF
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -2
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  IF ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')) THEN
    CALL POTRF_UNPACK_TRI('L', N, ADB, LDA, WORK(1, 1, 1), LDA)
    CALL POTRF_FACT_MAT_ONLY('L', N, A, LDA, WORK(1, 1, 3), LDA)
    CALL DGEMM('T', 'N', N, N, N, ONE, WORK(1, 1, 3), LDA, WORK(1, 1, 1), LDA, 0.0d0, WORK(1, 1, 2), LDA)
    CALL POTRF_PHI_STAR_L(N, WORK(1, 1, 2), LDA, WORK(1, 1, 1), LDA)

    CALL DTRSM('L', 'L', 'T', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
    CALL DTRSM('R', 'L', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

    CALL POTRF_SYM_FULL(N, WORK(1, 1, 1), LDA, ADB, LDA)
  ELSE
    CALL POTRF_UNPACK_TRI('U', N, ADB, LDA, WORK(1, 1, 1), LDA)
    CALL POTRF_FACT_MAT_ONLY('U', N, A, LDA, WORK(1, 1, 3), LDA)
    CALL DGEMM('N', 'T', N, N, N, ONE, WORK(1, 1, 1), LDA, WORK(1, 1, 3), LDA, 0.0d0, WORK(1, 1, 2), LDA)
    CALL POTRF_PHI_STAR_U(N, WORK(1, 1, 2), LDA, WORK(1, 1, 1), LDA)

    CALL DTRSM('L', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
    CALL DTRSM('R', 'U', 'T', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

    CALL POTRF_SYM_FULL(N, WORK(1, 1, 1), LDA, ADB, LDA)
  END IF

CONTAINS

  SUBROUTINE POTRF_FACT_MAT_ONLY(UP, NN, A, LDAF, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDO
    DOUBLE PRECISION, INTENT(IN) :: A(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO JJ = 1, NN
      DO II = 1, NN
        IF (ISLOW) THEN
          IF (II >= JJ) THEN
            OUT(II, JJ) = A(II, JJ)
          ELSE
            OUT(II, JJ) = 0.0d0
          END IF
        ELSE
          IF (II <= JJ) THEN
            OUT(II, JJ) = A(II, JJ)
          ELSE
            OUT(II, JJ) = 0.0d0
          END IF
        END IF
      END DO
    END DO
  END SUBROUTINE POTRF_FACT_MAT_ONLY

  SUBROUTINE POTRF_UNPACK_TRI(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    DOUBLE PRECISION, INTENT(IN) :: TRI(LDT, *)
    DOUBLE PRECISION, INTENT(OUT) :: FULL(LDF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO JJ = 1, NN
      DO II = 1, NN
        FULL(II, JJ) = 0.0d0
      END DO
    END DO
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = JJ, NN
          FULL(II, JJ) = TRI(II, JJ)
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ
          FULL(II, JJ) = TRI(II, JJ)
        END DO
      END DO
    END IF
  END SUBROUTINE POTRF_UNPACK_TRI

  SUBROUTINE POTRF_PHI_STAR_L(NN, G, LDG, H, LDH)
    INTEGER, INTENT(IN) :: NN, LDG, LDH
    DOUBLE PRECISION, INTENT(IN) :: G(LDG, *)
    DOUBLE PRECISION, INTENT(OUT) :: H(LDH, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        H(II, JJ) = 0.0d0
      END DO
    END DO
    DO JJ = 1, NN
      H(JJ, JJ) = 0.5d0 * G(JJ, JJ)
      DO II = JJ + 1, NN
        H(II, JJ) = G(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRF_PHI_STAR_L

  SUBROUTINE POTRF_PHI_STAR_U(NN, G, LDG, H, LDH)
    INTEGER, INTENT(IN) :: NN, LDG, LDH
    DOUBLE PRECISION, INTENT(IN) :: G(LDG, *)
    DOUBLE PRECISION, INTENT(OUT) :: H(LDH, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        H(II, JJ) = 0.0d0
      END DO
    END DO
    DO JJ = 1, NN
      H(JJ, JJ) = 0.5d0 * G(JJ, JJ)
      DO II = 1, JJ - 1
        H(II, JJ) = G(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRF_PHI_STAR_U

  SUBROUTINE POTRF_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE POTRF_SYM_FULL

END SUBROUTINE DPOTRF_B

