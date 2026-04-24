!  ZPOTRF_D: Forward-mode tangent for ZPOTRF (Cholesky), fixed UPLO.
!
!  Primal: A = L L^T (UPLO='L') or A = U^T U (UPLO='U'), A overwritten with the factor.
!
!  Forward rule (Giles 2008):
!    S = L^{-1} dA L^{-T},  X = Phi(S),  dL = L X
!  where Phi keeps strict triangle and halves the diagonal.
!  (Upper case similarly with U and X upper.)
!
!  On entry A is SPD, AD is a symmetric tangent (full OK); on exit A holds factor and
!  AD holds tangent of the factor in the same packed-triangle layout.
!
!  =====================================================================
SUBROUTINE ZPOTRF_D(UPLO, N, A, AD, LDA, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX*16, ALLOCATABLE :: WORK(:, :, :)

  INTEGER :: I, J
  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0)

  EXTERNAL :: ZPOTRF, ZTRSM, ZTRMM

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

  ALLOCATE(WORK(LDA, N, 3))

  CALL ZPOTRF(UPLO, N, A, LDA, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(WORK)
    RETURN
  END IF

  CALL POTRF_SYM_TO_FULL(UPLO, N, AD, LDA, WORK(1, 1, 1), LDA)

  IF ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')) THEN
    CALL ZTRSM('L', 'L', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
    CALL ZTRSM('R', 'L', 'C', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

    CALL POTRF_PHI_L(N, WORK(1, 1, 1), LDA, WORK(1, 1, 2), LDA)
    DO J = 1, N
      DO I = 1, N
        WORK(I, J, 3) = WORK(I, J, 2)
      END DO
    END DO
    CALL ZTRMM('L', 'L', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)

    CALL POTRF_SCATTER_TRI('L', N, WORK(1, 1, 3), LDA, AD, LDA)
  ELSE
    CALL ZTRSM('L', 'U', 'C', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)
    CALL ZTRSM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 1), LDA)

    CALL POTRF_PHI_U(N, WORK(1, 1, 1), LDA, WORK(1, 1, 2), LDA)
    DO J = 1, N
      DO I = 1, N
        WORK(I, J, 3) = WORK(I, J, 2)
      END DO
    END DO
    CALL ZTRMM('R', 'U', 'N', 'N', N, N, ONE, A, LDA, WORK(1, 1, 3), LDA)

    CALL POTRF_SCATTER_TRI('U', N, WORK(1, 1, 3), LDA, AD, LDA)
  END IF

  DEALLOCATE(WORK)

CONTAINS

  SUBROUTINE POTRF_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAA, LDAF
    COMPLEX*16, INTENT(IN) :: ASYM(LDAA, *)
    COMPLEX*16, INTENT(OUT) :: AFULL(LDAF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = dconjg(ASYM(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = dconjg(ASYM(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE POTRF_SYM_TO_FULL

  SUBROUTINE POTRF_PHI_L(NN, S, LDS, X, LDX)
    INTEGER, INTENT(IN) :: NN, LDS, LDX
    COMPLEX*16, INTENT(IN) :: S(LDS, *)
    COMPLEX*16, INTENT(OUT) :: X(LDX, *)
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
  END SUBROUTINE POTRF_PHI_L

  SUBROUTINE POTRF_PHI_U(NN, S, LDS, X, LDX)
    INTEGER, INTENT(IN) :: NN, LDS, LDX
    COMPLEX*16, INTENT(IN) :: S(LDS, *)
    COMPLEX*16, INTENT(OUT) :: X(LDX, *)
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
  END SUBROUTINE POTRF_PHI_U

  SUBROUTINE POTRF_SCATTER_TRI(UP, NN, TRI, LDT, OUT, LDO)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDO
    COMPLEX*16, INTENT(IN) :: TRI(LDT, *)
    COMPLEX*16, INTENT(OUT) :: OUT(LDO, *)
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
  END SUBROUTINE POTRF_SCATTER_TRI

END SUBROUTINE ZPOTRF_D

