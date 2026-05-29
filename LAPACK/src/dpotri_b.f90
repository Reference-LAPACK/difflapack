!  DPOTRI_B: Reverse-mode (adjoint) for DPOTRI (SPD inverse via Cholesky).
!
!  Primal: Ainv = inv(A) (symmetric). Reverse rule:
!    A_bar = -Ainv * Ainv_bar * Ainv   (all symmetric in exact arithmetic).
!
!  On entry A holds inv(A) in the triangle per UPLO; ADB holds cotangent on inv(A) in the
!  same triangle. On exit ADB is the cotangent on the original symmetric A (full matrix).
!
!  Local scratch stores Ainv and Ainv_bar as full matrices.
!  =====================================================================
SUBROUTINE DPOTRI_B(UPLO, N, A, ADB, LDA, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: ADB(LDA, *)
  DOUBLE PRECISION, ALLOCATABLE :: WFULL(:, :), WBAR(:, :), WTMP(:, :)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: DGEMM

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

  ALLOCATE(WFULL(LDA, N), WBAR(LDA, N), WTMP(LDA, N))

  CALL POTRIB_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)
  CALL POTRIB_TRI_TO_FULL(UPLO, N, ADB, LDA, WBAR, LDA)

  CALL DGEMM('N', 'N', N, N, N, ONE, WBAR, LDA, WFULL, LDA, ZERO, WTMP, LDA)
  CALL DGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, WTMP, LDA, ZERO, ADB, LDA)

  CALL POTRIB_SYM_FULL(N, ADB, LDA, WTMP, LDA)
  CALL POTRIB_COPY(N, WTMP, LDA, ADB, LDA)

  DEALLOCATE(WFULL, WBAR, WTMP)

CONTAINS

  SUBROUTINE POTRIB_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRIB_COPY

  SUBROUTINE POTRIB_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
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
  END SUBROUTINE POTRIB_TRI_TO_FULL

  SUBROUTINE POTRIB_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE POTRIB_SYM_FULL

END SUBROUTINE DPOTRI_B

