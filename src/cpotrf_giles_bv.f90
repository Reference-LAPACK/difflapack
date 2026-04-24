!  CPOTRF_BV: Vector reverse-mode (adjoint) for CPOTRF (Cholesky).
!
!  Same mathematics as NDIR independent CPOTRF_B calls; one factor A.
!
!  adb(NDIR, LDA, N), WORK(LDA,N,3,NDIR).
!  =====================================================================
SUBROUTINE CPOTRF_BV(UPLO, N, A, ADB, LDA, INFO, NDIR, WORK)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(INOUT) :: adb(NDIR, LDA, N)
  COMPLEX, INTENT(INOUT) :: WORK(NDIR, LDA, N, 3)

  INTEGER :: IDIR
  INTEGER :: I, J
  COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0)
  COMPLEX :: adb_dir(LDA, N)

  EXTERNAL :: CGEMM, CTRSM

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

  DO IDIR = 1, NDIR
    BLOCK
      COMPLEX :: WDIR(LDA, N, 3)
      DO J = 1, N
        DO I = 1, N
          adb_dir(I, J) = adb(IDIR, I, J)
        END DO
      END DO
      IF ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')) THEN
        CALL POTRFBV_UNPACK_TRI('L', N, adb_dir, LDA, WDIR(1, 1, 1), LDA)
        CALL POTRFBV_FACT_MAT_ONLY('L', N, A, LDA, WDIR(1, 1, 3), LDA)
        CALL CGEMM('C', 'N', N, N, N, ONE, WDIR(1, 1, 3), LDA, WDIR(1, 1, 1), LDA, (0.0e0, 0.0e0), &
             WDIR(1, 1, 2), LDA)
        CALL POTRFBV_PHI_STAR_L(N, WDIR(1, 1, 2), LDA, WDIR(1, 1, 1), LDA)

        CALL CTRSM('L', 'L', 'C', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
        CALL CTRSM('R', 'L', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
      ELSE
        CALL POTRFBV_UNPACK_TRI('U', N, adb_dir, LDA, WDIR(1, 1, 1), LDA)
        CALL POTRFBV_FACT_MAT_ONLY('U', N, A, LDA, WDIR(1, 1, 3), LDA)
        CALL CGEMM('N', 'C', N, N, N, ONE, WDIR(1, 1, 1), LDA, WDIR(1, 1, 3), LDA, (0.0e0, 0.0e0), &
             WDIR(1, 1, 2), LDA)
        CALL POTRFBV_PHI_STAR_U(N, WDIR(1, 1, 2), LDA, WDIR(1, 1, 1), LDA)

        CALL CTRSM('L', 'U', 'N', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
        CALL CTRSM('R', 'U', 'C', 'N', N, N, ONE, A, LDA, WDIR(1, 1, 1), LDA)
      END IF

      DO J = 1, N
        DO I = 1, N
          adb_dir(I, J) = 0.5e0 * (WDIR(I, J, 1) + conjg(WDIR(J, I, 1)))
        END DO
      END DO
      DO J = 1, N
        DO I = 1, N
          adb(IDIR, I, J) = adb_dir(I, J)
        END DO
      END DO
    END BLOCK
  END DO

CONTAINS

  SUBROUTINE POTRFBV_FACT_MAT_ONLY(UP, NN, A, LDAF, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDO
    COMPLEX, INTENT(IN) :: A(LDAF, *)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO JJ = 1, NN
      DO II = 1, NN
        IF (ISLOW) THEN
          IF (II >= JJ) THEN
            OUT(II, JJ) = A(II, JJ)
          ELSE
            OUT(II, JJ) = 0.0e0
          END IF
        ELSE
          IF (II <= JJ) THEN
            OUT(II, JJ) = A(II, JJ)
          ELSE
            OUT(II, JJ) = 0.0e0
          END IF
        END IF
      END DO
    END DO
  END SUBROUTINE POTRFBV_FACT_MAT_ONLY

  SUBROUTINE POTRFBV_UNPACK_TRI(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    COMPLEX, INTENT(IN) :: TRI(LDT, *)
    COMPLEX, INTENT(OUT) :: FULL(LDF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO JJ = 1, NN
      DO II = 1, NN
        FULL(II, JJ) = 0.0e0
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
  END SUBROUTINE POTRFBV_UNPACK_TRI

  SUBROUTINE POTRFBV_PHI_STAR_L(NN, G, LDG, H, LDH)
    INTEGER, INTENT(IN) :: NN, LDG, LDH
    COMPLEX, INTENT(IN) :: G(LDG, *)
    COMPLEX, INTENT(OUT) :: H(LDH, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        H(II, JJ) = 0.0e0
      END DO
    END DO
    DO JJ = 1, NN
      H(JJ, JJ) = 0.5e0 * G(JJ, JJ)
      DO II = JJ + 1, NN
        H(II, JJ) = G(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRFBV_PHI_STAR_L

  SUBROUTINE POTRFBV_PHI_STAR_U(NN, G, LDG, H, LDH)
    INTEGER, INTENT(IN) :: NN, LDG, LDH
    COMPLEX, INTENT(IN) :: G(LDG, *)
    COMPLEX, INTENT(OUT) :: H(LDH, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        H(II, JJ) = 0.0e0
      END DO
    END DO
    DO JJ = 1, NN
      H(JJ, JJ) = 0.5e0 * G(JJ, JJ)
      DO II = 1, JJ - 1
        H(II, JJ) = G(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRFBV_PHI_STAR_U

END SUBROUTINE CPOTRF_BV

