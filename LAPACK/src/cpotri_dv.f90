!  CPOTRI_DV: Vector forward-mode tangent for CPOTRI (SPD inverse via Cholesky).
!
!  Primal (LAPACK): CPOTRI assumes A already holds CPOTRF factors (triangle per UPLO).
!  This wrapper follows that contract (no internal CPOTRF call).
!
!  For each direction apply dAinv = -Ainv dA Ainv.
!
!  ad(NDIR, LDA, N). DASAVE(LDA,N,NDIR) stores symmetric dA per direction (full).
!  WFULL(LDA,N) stores Ainv full. WTMP(LDA,N) scratch.
!  Stack vs heap: see DPOTRI_DV (STACK_MAX_ELEM; peak 4*LDA*N complex scalars).
!  =====================================================================
SUBROUTINE CPOTRI_DV(UPLO, N, A, AD, LDA, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(INOUT) :: A(LDA, *)
  COMPLEX, INTENT(INOUT) :: AD(NDIR, LDA, N)
  COMPLEX, ALLOCATABLE :: DASAVE_h(:, :), WFULL_h(:, :), WTMP_h(:, :), ATMP_h(:, :)

  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  INTEGER(KIND=8) :: need_dp
  LOGICAL :: use_heap

  EXTERNAL :: CPOTRI, CGEMM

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

  CALL CPOTRI(UPLO, N, A, LDA, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  need_dp = 4_8*INT(LDA, KIND=8)*INT(N, KIND=8)
  use_heap = need_dp > STACK_MAX_ELEM

  IF (.NOT. use_heap) THEN
    BLOCK
      COMPLEX :: DASAVE(LDA, N), WFULL(LDA, N), WTMP(LDA, N), ATMP(LDA, N)
      CALL POTRI_DV_RUN(DASAVE, WFULL, WTMP, ATMP)
    END BLOCK
  ELSE
    ALLOCATE(DASAVE_h(LDA, N), WFULL_h(LDA, N), WTMP_h(LDA, N), ATMP_h(LDA, N))
    CALL POTRI_DV_RUN(DASAVE_h, WFULL_h, WTMP_h, ATMP_h)
    DEALLOCATE(DASAVE_h, WFULL_h, WTMP_h, ATMP_h)
  END IF

CONTAINS

  SUBROUTINE POTRI_DV_RUN(DASAVE, WFULL, WTMP, ATMP)
    COMPLEX :: DASAVE(LDA, N), WFULL(LDA, N), WTMP(LDA, N), ATMP(LDA, N)

    INTEGER :: IDIR, II, JJ
    COMPLEX, PARAMETER :: ONE = (1.0e0, 0.0e0), MONE = (-1.0e0, 0.0e0), ZERO = (0.0e0, 0.0e0)

    CALL POTRIDV_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)

    DO IDIR = 1, NDIR
      DO JJ = 1, N
        DO II = 1, N
          ATMP(II, JJ) = AD(IDIR, II, JJ)
        END DO
      END DO
      CALL POTRIDV_SYM_TO_FULL(UPLO, N, ATMP, LDA, DASAVE, LDA)
      CALL CGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
      CALL CGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, ATMP, LDA)
      CALL POTRIDV_SYM_FULL(N, ATMP, LDA, WTMP, LDA)
      DO JJ = 1, N
        DO II = 1, N
          AD(IDIR, II, JJ) = WTMP(II, JJ)
        END DO
      END DO
    END DO
  END SUBROUTINE POTRI_DV_RUN

  SUBROUTINE POTRIDV_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX, INTENT(IN) :: X(LDX, *)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE POTRIDV_COPY

  SUBROUTINE POTRIDV_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAA, LDAF
    COMPLEX, INTENT(IN) :: ASYM(LDAA, *)
    COMPLEX, INTENT(OUT) :: AFULL(LDAF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = conjg(ASYM(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = conjg(ASYM(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE POTRIDV_SYM_TO_FULL

  SUBROUTINE POTRIDV_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDT, LDF
    COMPLEX, INTENT(IN) :: TRI(LDT, *)
    COMPLEX, INTENT(OUT) :: FULL(LDF, *)
    LOGICAL :: ISLOW
    INTEGER :: II, JJ
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (ISLOW) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II >= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = conjg(TRI(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = conjg(TRI(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE POTRIDV_TRI_TO_FULL

  SUBROUTINE POTRIDV_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX, INTENT(IN) :: X(LDX, *)
    COMPLEX, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5e0 * (X(II, JJ) + conjg(X(JJ, II)))
      END DO
    END DO
  END SUBROUTINE POTRIDV_SYM_FULL

END SUBROUTINE CPOTRI_DV

