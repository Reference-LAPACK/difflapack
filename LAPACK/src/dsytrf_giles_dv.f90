!  DSYTRF_DV: Vector forward mode for DSYTRF (1×1 pivots only).
!
!  One DSYTRF and one DSYCONV/L build; for each direction, same pushforward as DSYTRF_D.
!
!  ad(NDIR, LDA, N), WMAT(LDA,N,7,NDIR); E(N); WORK,LWORK for DSYTRF (require LWORK >= 1).
!  Unsupported 2×2 pivots: INFO = -303 (DV limitation; distinct from NDIR = -10).
!
!  Workspace: for small problems WMAT/E/AD_DIR live on the stack (BLOCK); when
!  LDA*N*7*NDIR + N + LDA*N exceeds STACK_MAX_ELEM double-precision slots, heap
!  ALLOCATE is used to avoid blowing the thread stack (~8 bytes per DP on typical platforms).
!  =====================================================================
SUBROUTINE DSYTRF_DV(UPLO, N, A, AD, LDA, IPIV, WORK, LWORK, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, LWORK, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: ad(NDIR, LDA, N)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, ALLOCATABLE :: WMAT_h(:, :, :, :)
  DOUBLE PRECISION, ALLOCATABLE :: E_h(:)
  DOUBLE PRECISION, ALLOCATABLE :: AD_DIR_h(:, :)

  EXTERNAL :: DSYTRF, DSYCONV, DTRSM, DTRMM

  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  INTEGER(KIND=8) :: need_dp
  LOGICAL :: use_heap

  INFO = 0
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (NDIR < 1) THEN
    INFO = -10
    RETURN
  END IF
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < 1) THEN
    INFO = -7
    RETURN
  END IF

  CALL DSYTRF(UPLO, N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    RETURN
  END IF

  IF (.NOT. DSYDV_ONLY_1X1(N, IPIV)) THEN
    INFO = -303
    RETURN
  END IF

  need_dp = INT(LDA, KIND=8)*INT(N, KIND=8)*7_8*INT(NDIR, KIND=8) &
       & + INT(N, KIND=8) + INT(LDA, KIND=8)*INT(N, KIND=8)
  use_heap = need_dp > STACK_MAX_ELEM

  IF (.NOT. use_heap) THEN
    BLOCK
      DOUBLE PRECISION :: WMAT(LDA, N, 7, NDIR)
      DOUBLE PRECISION :: E(N)
      DOUBLE PRECISION :: AD_DIR(LDA, N)
      CALL DSYDV_PUSH_FORWARD(WMAT, E, AD_DIR)
    END BLOCK
  ELSE
    ALLOCATE(WMAT_h(LDA, N, 7, NDIR), E_h(N), AD_DIR_h(LDA, N))
    CALL DSYDV_PUSH_FORWARD(WMAT_h, E_h, AD_DIR_h)
    DEALLOCATE(WMAT_h, E_h, AD_DIR_h)
  END IF

CONTAINS

  SUBROUTINE DSYDV_PUSH_FORWARD(WMAT, E, AD_DIR)
    DOUBLE PRECISION :: WMAT(LDA, N, 7, NDIR)
    DOUBLE PRECISION :: E(N)
    DOUBLE PRECISION :: AD_DIR(LDA, N)

    INTEGER :: I, J, IDIR, PIV(N)
    LOGICAL :: ISLOW
    DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0

    CALL SYDV_IPIV_TO_PERM(UPLO, N, IPIV, PIV)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 3, 1) = A(I, J)
      END DO
    END DO
    CALL DSYCONV(UPLO, 'C', N, WMAT(1, 1, 3, 1), LDA, IPIV, E, INFO)
    IF (INFO /= 0) THEN
      RETURN
    END IF

    ISLOW = (UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')
    IF (ISLOW) THEN
      CALL SYDV_BUILD_UNIT_L(UPLO, N, WMAT(1, 1, 3, 1), LDA, WMAT(1, 1, 4, 1), LDA)
    ELSE
      CALL SYDV_BUILD_UNIT_U(N, WMAT(1, 1, 3, 1), LDA, WMAT(1, 1, 4, 1), LDA)
    END IF

    DO IDIR = 1, NDIR
      DO J = 1, N
        DO I = 1, N
          AD_DIR(I, J) = ad(IDIR, I, J)
        END DO
      END DO
      CALL SYDV_SYMM_DASAVE_TO_FULL(UPLO, N, AD_DIR, LDA, WMAT(1, 1, 1, IDIR), LDA)
      CALL SYDV_APPLY_PERM_SYM(N, WMAT(1, 1, 1, IDIR), LDA, PIV, WMAT(1, 1, 2, IDIR), LDA)

      DO J = 1, N
        DO I = 1, N
          WMAT(I, J, 5, IDIR) = WMAT(I, J, 2, IDIR)
        END DO
      END DO
      IF (ISLOW) THEN
        CALL DTRSM('L', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 5, IDIR), LDA)
        CALL DTRSM('R', 'L', 'T', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 5, IDIR), LDA)
      ELSE
        CALL DTRSM('L', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 5, IDIR), LDA)
        CALL DTRSM('R', 'U', 'T', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 5, IDIR), LDA)
      END IF

      CALL SYDV_FORM_T_FROM_F_LD(UPLO, N, WMAT(1, 1, 3, 1), LDA, WMAT(1, 1, 5, IDIR), LDA, &
           WMAT(1, 1, 7, IDIR), LDA)

      DO J = 1, N
        DO I = 1, N
          WMAT(I, J, 6, IDIR) = WMAT(I, J, 7, IDIR)
        END DO
      END DO
      IF (ISLOW) THEN
        CALL DTRMM('L', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 6, IDIR), LDA)

        CALL SYDV_SCATTER_DL_FACTOR_L(UPLO, N, WMAT(1, 1, 6, IDIR), LDA, WMAT(1, 1, 5, IDIR), LDA, &
             AD_DIR, LDA)
      ELSE
        CALL DTRMM('L', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 4, 1), LDA, WMAT(1, 1, 6, IDIR), LDA)

        DO J = 1, N
          DO I = 1, N
            WMAT(I, J, 7, IDIR) = WMAT(J, I, 6, IDIR)
          END DO
        END DO

        CALL SYDV_SCATTER_DL_FACTOR_L(UPLO, N, WMAT(1, 1, 7, IDIR), LDA, WMAT(1, 1, 5, IDIR), LDA, &
             AD_DIR, LDA)
      END IF

      DO J = 1, N
        DO I = 1, N
          ad(IDIR, I, J) = AD_DIR(I, J)
        END DO
      END DO
    END DO
  END SUBROUTINE DSYDV_PUSH_FORWARD

  LOGICAL FUNCTION DSYDV_ONLY_1X1(NN, IPV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER :: K
    DSYDV_ONLY_1X1 = .TRUE.
    DO K = 1, NN
      IF (IPV(K) < 0) THEN
        DSYDV_ONLY_1X1 = .FALSE.
        RETURN
      END IF
    END DO
  END FUNCTION DSYDV_ONLY_1X1

  SUBROUTINE SYDV_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE SYDV_IPIV_TO_PERM

  SUBROUTINE SYDV_APPLY_PERM_SYM(NN, SIN, LDS, PV, SOUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDS, LDO, PV(NN)
    DOUBLE PRECISION, INTENT(IN) :: SIN(LDS, *)
    DOUBLE PRECISION, INTENT(OUT) :: SOUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        SOUT(II, JJ) = SIN(PV(II), PV(JJ))
      END DO
    END DO
  END SUBROUTINE SYDV_APPLY_PERM_SYM

  SUBROUTINE SYDV_SYMM_DASAVE_TO_FULL(UP, NN, ADD, LDD, SFULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDD, LDF
    DOUBLE PRECISION, INTENT(IN) :: ADD(LDD, *)
    DOUBLE PRECISION, INTENT(OUT) :: SFULL(LDF, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II > JJ) THEN
            SFULL(II, JJ) = ADD(II, JJ)
          ELSE
            SFULL(II, JJ) = ADD(JJ, II)
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II < JJ) THEN
            SFULL(II, JJ) = ADD(II, JJ)
          ELSE
            SFULL(II, JJ) = ADD(JJ, II)
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE SYDV_SYMM_DASAVE_TO_FULL

  SUBROUTINE SYDV_BUILD_UNIT_L(UP, NN, AC, LDA2, LMAT, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDL
    DOUBLE PRECISION, INTENT(IN) :: AC(LDA2, *)
    DOUBLE PRECISION, INTENT(OUT) :: LMAT(LDL, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        LMAT(II, JJ) = 0.0d0
      END DO
    END DO
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II > JJ) THEN
            LMAT(II, JJ) = AC(II, JJ)
          ELSE IF (II == JJ) THEN
            LMAT(II, JJ) = 1.0d0
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II > JJ) THEN
            LMAT(II, JJ) = AC(JJ, II)
          ELSE IF (II == JJ) THEN
            LMAT(II, JJ) = 1.0d0
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE SYDV_BUILD_UNIT_L

  SUBROUTINE SYDV_FORM_T_FROM_F_LD(UP, NN, AC, LDA2, F, LDF, T, LDT)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDF, LDT
    DOUBLE PRECISION, INTENT(IN) :: AC(LDA2, *), F(LDF, *)
    DOUBLE PRECISION, INTENT(OUT) :: T(LDT, *)
    INTEGER :: II, JJ
    DOUBLE PRECISION :: DJ
    LOGICAL :: LSLOC
    DO JJ = 1, NN
      DO II = 1, NN
        T(II, JJ) = 0.0d0
      END DO
    END DO
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = SIGN(1.0d-300, DJ)
        DO II = JJ + 1, NN
          T(II, JJ) = F(II, JJ) / DJ
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = SIGN(1.0d-300, DJ)
        DO II = 1, JJ - 1
          T(II, JJ) = F(II, JJ) / DJ
        END DO
      END DO
    END IF
  END SUBROUTINE SYDV_FORM_T_FROM_F_LD

  SUBROUTINE SYDV_BUILD_UNIT_U(NN, AC, LDA2, UMAT, LDU)
    INTEGER, INTENT(IN) :: NN, LDA2, LDU
    DOUBLE PRECISION, INTENT(IN) :: AC(LDA2, *)
    DOUBLE PRECISION, INTENT(OUT) :: UMAT(LDU, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        UMAT(II, JJ) = 0.0d0
      END DO
    END DO
    DO JJ = 1, NN
      DO II = 1, JJ
        IF (II < JJ) THEN
          UMAT(II, JJ) = AC(II, JJ)
        ELSE IF (II == JJ) THEN
          UMAT(II, JJ) = 1.0d0
        END IF
      END DO
    END DO
  END SUBROUTINE SYDV_BUILD_UNIT_U

  SUBROUTINE SYDV_SCATTER_DL_FACTOR_L(UP, NN, DLMAT, LDD, F, LDF, ADD, LAD)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDD, LDF, LAD
    DOUBLE PRECISION, INTENT(IN) :: DLMAT(LDD, *), F(LDF, *)
    DOUBLE PRECISION, INTENT(OUT) :: ADD(LAD, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = JJ + 1, NN
          ADD(II, JJ) = DLMAT(II, JJ)
        END DO
        ADD(JJ, JJ) = F(JJ, JJ)
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ - 1
          ADD(II, JJ) = DLMAT(JJ, II)
        END DO
        ADD(JJ, JJ) = F(JJ, JJ)
      END DO
    END IF
  END SUBROUTINE SYDV_SCATTER_DL_FACTOR_L

END SUBROUTINE DSYTRF_DV
