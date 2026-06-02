!  DPOTRF_DV: Vector forward-mode tangent for DPOTRF (Cholesky).
!
!  One DPOTRF; for each direction apply DPOTRF_D pushforward algebra with shared factor.
!
!  ad(NDIR, LDA, N). WORK is scratch (LDA,N,3,*) with final extent >= NDIR.
!  =====================================================================
SUBROUTINE DPOTRF_DV(UPLO, N, A, AD, LDA, INFO, NDIR, WORK)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: AD(NDIR, LDA, N)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(LDA, N, 3, *)

  INTEGER :: I, J, IDIR
  DOUBLE PRECISION :: ATMP(LDA, N)
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

  EXTERNAL :: DPOTRF, DTRSM, DTRMM

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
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

  CALL DPOTRF(UPLO, N, A, LDA, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        ATMP(I, J) = AD(IDIR, I, J)
      END DO
    END DO
    CALL POTRFV_SYM_TO_FULL(UPLO, N, ATMP, LDA, WORK(1, 1, 1, IDIR), LDA)

    IF ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')) THEN
      CALL DTRSM('L', 'L', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1, IDIR), LDA)
      CALL DTRSM('R', 'L', 'T', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1, IDIR), LDA)

      CALL POTRFV_PHI_L(N, WORK(1, 1, 1, IDIR), LDA, WORK(1, 1, 2, IDIR), LDA)
      DO J = 1, N
        DO I = 1, N
          WORK(I, J, 3, IDIR) = WORK(I, J, 2, IDIR)
        END DO
      END DO
      CALL DTRMM('L', 'L', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3, IDIR), LDA)

      CALL POTRFV_SCATTER_TRI('L', N, WORK(1, 1, 3, IDIR), LDA, ATMP, LDA)
    ELSE
      CALL DTRSM('L', 'U', 'T', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1, IDIR), LDA)
      CALL DTRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1, IDIR), LDA)

      CALL POTRFV_PHI_U(N, WORK(1, 1, 1, IDIR), LDA, WORK(1, 1, 2, IDIR), LDA)
      DO J = 1, N
        DO I = 1, N
          WORK(I, J, 3, IDIR) = WORK(I, J, 2, IDIR)
        END DO
      END DO
      CALL DTRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3, IDIR), LDA)

      CALL POTRFV_SCATTER_TRI('U', N, WORK(1, 1, 3, IDIR), LDA, ATMP, LDA)
    END IF

    DO J = 1, N
      DO I = 1, N
        AD(IDIR, I, J) = ATMP(I, J)
      END DO
    END DO
  END DO

CONTAINS

  SUBROUTINE POTRFV_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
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
  END SUBROUTINE POTRFV_SYM_TO_FULL

  SUBROUTINE POTRFV_PHI_L(NN, S, LDS, X, LDX)
    INTEGER, INTENT(IN) :: NN, LDS, LDX
    DOUBLE PRECISION, INTENT(IN) :: S(LDS, *)
    DOUBLE PRECISION, INTENT(OUT) :: X(LDX, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        X(II, JJ) = 0.0d0
      END DO
    END DO
    DO JJ = 1, NN
      X(JJ, JJ) = 0.5d0 * S(JJ, JJ)
      DO II = JJ + 1, NN
        X(II, JJ) = S(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRFV_PHI_L

  SUBROUTINE POTRFV_PHI_U(NN, S, LDS, X, LDX)
    INTEGER, INTENT(IN) :: NN, LDS, LDX
    DOUBLE PRECISION, INTENT(IN) :: S(LDS, *)
    DOUBLE PRECISION, INTENT(OUT) :: X(LDX, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        X(II, JJ) = 0.0d0
      END DO
    END DO
    DO JJ = 1, NN
      X(JJ, JJ) = 0.5d0 * S(JJ, JJ)
      DO II = 1, JJ - 1
        X(II, JJ) = S(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRFV_PHI_U

  SUBROUTINE POTRFV_SCATTER_TRI(UP, NN, TRI, LDT, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDO
    DOUBLE PRECISION, INTENT(IN) :: TRI(LDT, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.0d0
      END DO
    END DO
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = JJ, NN
          OUT(II, JJ) = TRI(II, JJ)
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ
          OUT(II, JJ) = TRI(II, JJ)
        END DO
      END DO
    END IF
  END SUBROUTINE POTRFV_SCATTER_TRI

END SUBROUTINE DPOTRF_DV

