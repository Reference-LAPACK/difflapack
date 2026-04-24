!  SPOTRI_BV: Vector reverse-mode (adjoint) for SPOTRI.
!
!  For each direction:
!    A_bar = -Ainv * Ainv_bar * Ainv
!  with symmetric storage on input, full symmetric on output.
!
!  WFULL(LDA,N) stores Ainv full. WTMP(LDA,N) scratch.
!  =====================================================================
SUBROUTINE SPOTRI_BV(UPLO, N, A, ADB, LDA, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(INOUT) :: adb(NDIR, LDA, N)
  REAL, ALLOCATABLE :: WFULL(:, :), WTMP(:, :)

  INTEGER :: IDIR
  REAL, PARAMETER :: ONE = 1.0e0, MONE = -1.0e0, ZERO = 0.0e0
  REAL :: adb_dir(LDA, N)

  EXTERNAL :: SGEMM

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
    CALL SGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, adb_dir, LDA)
    CALL SGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL POTRIBV_SYM_FULL(N, WTMP, LDA, adb_dir, LDA)
    adb(IDIR, :, :) = adb_dir(:, :)
  END DO

  DEALLOCATE(WFULL, WTMP)

CONTAINS

  SUBROUTINE POTRIBV_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    REAL, INTENT(IN) :: TRI(LDT, *)
    REAL, INTENT(OUT) :: FULL(LDF, *)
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
    REAL, INTENT(IN) :: X(LDX, *)
    REAL, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5e0 * (X(II, JJ) + X(JJ, II))
      END DO
    END DO
  END SUBROUTINE POTRIBV_SYM_FULL

END SUBROUTINE SPOTRI_BV

