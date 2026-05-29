!  DPOTRI_BV: Vector reverse-mode (adjoint) for DPOTRI.
!
!  For each direction:
!    A_bar = -Ainv * Ainv_bar * Ainv
!  with symmetric storage on input, full symmetric on output.
!
!  WFULL(LDA,N) stores Ainv full. WTMP(LDA,N) scratch.
!  =====================================================================
SUBROUTINE DPOTRI_BV(UPLO, N, A, ADB, LDA, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: adb(NDIR, LDA, N)
  DOUBLE PRECISION, ALLOCATABLE :: WFULL(:, :), WTMP(:, :)

  INTEGER :: IDIR
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0
  DOUBLE PRECISION :: adb_dir(LDA, N)

  EXTERNAL :: DGEMM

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

  ALLOCATE(WFULL(LDA, N), WTMP(LDA, N))
  CALL POTRIBV_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)

  DO IDIR = 1, NDIR
    adb_dir(:, :) = adb(IDIR, :, :)
    CALL POTRIBV_TRI_TO_FULL(UPLO, N, adb_dir, LDA, WTMP, LDA)
    CALL DGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, adb_dir, LDA)
    CALL DGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL POTRIBV_SYM_FULL(N, WTMP, LDA, adb_dir, LDA)
    adb(IDIR, :, :) = adb_dir(:, :)
  END DO

  DEALLOCATE(WFULL, WTMP)

CONTAINS

  SUBROUTINE POTRIBV_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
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
  END SUBROUTINE POTRIBV_TRI_TO_FULL

  SUBROUTINE POTRIBV_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE POTRIBV_SYM_FULL

END SUBROUTINE DPOTRI_BV

