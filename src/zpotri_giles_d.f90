!  ZPOTRI_D: Forward-mode tangent for ZPOTRI (SPD inverse via Cholesky).
!
!  Primal (LAPACK): ZPOTRI assumes A already holds ZPOTRF factors (triangle per UPLO).
!  This wrapper follows that contract (no internal ZPOTRF call).
!  For fixed pivots (always for Cholesky), the inverse rule is
!    d(inv(A)) = -inv(A) dA inv(A).
!
!  On entry A is SPD, AD is symmetric tangent (full OK). On exit A is inv(A) (triangle)
!  and AD is d(inv(A)) returned as a full symmetric matrix.
!
!  Local scratch stores dA and inv(A) as full matrices.
!  =====================================================================
SUBROUTINE ZPOTRI_D(UPLO, N, A, AD, LDA, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX*16 :: DASAVE(LDA, N), WFULL(LDA, N), WTMP(LDA, N)

  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0), MONE = (-1.0d0, 0.0d0), ZERO = (0.0d0, 0.0d0)

  EXTERNAL :: ZPOTRI, ZGEMM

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

  CALL POTRI_SYM_TO_FULL(UPLO, N, AD, LDA, DASAVE, LDA)

  CALL ZPOTRI(UPLO, N, A, LDA, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  CALL POTRI_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)

  CALL ZGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
  CALL ZGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, AD, LDA)

  CALL POTRI_SYM_FULL(N, AD, LDA, WTMP, LDA)
  CALL POTRI_COPY(N, WTMP, LDA, AD, LDA)

CONTAINS

  SUBROUTINE POTRI_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX*16, INTENT(IN) :: X(LDX, *)
    COMPLEX*16, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRI_COPY

  SUBROUTINE POTRI_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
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
  END SUBROUTINE POTRI_SYM_TO_FULL

  SUBROUTINE POTRI_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    COMPLEX*16, INTENT(IN) :: TRI(LDT, *)
    COMPLEX*16, INTENT(OUT) :: FULL(LDF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = dconjg(TRI(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = dconjg(TRI(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE POTRI_TRI_TO_FULL

  SUBROUTINE POTRI_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX*16, INTENT(IN) :: X(LDX, *)
    COMPLEX*16, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + dconjg(X(JJ, II)))
      END DO
    END DO
  END SUBROUTINE POTRI_SYM_FULL

END SUBROUTINE ZPOTRI_D

