!  ZHETRF_D: Forward-mode tangent for ZHETRF (Bunch–Kaufman) with frozen pivots.
!
!  When all pivots are 1×1, in the permuted frame B_{ij} = A_{p(i),p(j)} one has
!  (after ZSYCONV) either B = L D L^T (UPLO='L', unit-lower L) or B = U D U^T (UPLO='U',
!  unit-upper U).  Then, with pivots fixed,
!    L D L^T:  F = L^{-1} dB L^{-T},  T_ij = F_ij / D_j (i>j),  dD_i = F_ii,  dL = L T,
!    U D U^T:  F = U^{-1} dB U^{-T},  T_ij = F_ij / D_j (i<j),  dD_i = F_ii,  dU = U T,
!  packed like post-ZHETRF factors (strict triangle + diagonal D).
!
!  Requires ipiv(k) > 0 for all k (no 2×2 blocks); else INFO = -303 (DV limitation).
!
!  WMAT(LDA,N,7), E(N); WORK,LWORK for ZHETRF (require LWORK >= 1, same as LAPACK).
!  =====================================================================
SUBROUTINE ZHETRF_D(UPLO, N, A, AD, LDA, IPIV, WORK, LWORK, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(OUT) :: IPIV(*)
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: WORK(*)
  COMPLEX*16 :: WMAT(LDA, N, 7)
  COMPLEX*16 :: E(N)

  EXTERNAL :: ZHETRF, ZSYCONV, ZTRSM, ZTRMM

  INTEGER :: I, J, PIV(N)
  LOGICAL :: ISLOW
  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0)
  INFO = 0
  IF (N < 0) THEN
    INFO = -2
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

  CALL SYMM_DASAVE_TO_FULL(UPLO, N, AD, LDA, WMAT(1, 1, 1), LDA)

  CALL ZHETRF(UPLO, N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    write(*,*) "ZHETRF_D: ZHETRF FAILURE" 
    INFO = -99
    RETURN
  END IF

  IF (.NOT. DHETRF_ONLY_1X1(N, IPIV)) THEN
    write(*,*) "ZHETRF_D: .NOT. DHETRF_ONLY_1X1(N, IPIV)" 
    INFO = -303
    RETURN
  END IF

  CALL HETRF_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  CALL APPLY_PERM_SYM(N, WMAT(1, 1, 1), LDA, PIV, WMAT(1, 1, 2), LDA)

  DO J = 1, N
    DO I = 1, N
      WMAT(I, J, 3) = A(I, J)
    END DO
  END DO
  CALL ZSYCONV(UPLO, 'C', N, WMAT(1, 1, 3), LDA, IPIV, E, INFO)
  IF (INFO /= 0) THEN
    INFO = -21
    write(*,*) "ZHETRF_D: ZSYCONV FAILURE" 
    RETURN
  END IF

  ISLOW = (UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')

  IF (ISLOW) THEN
    CALL BUILD_UNIT_L_FROM_SYCONV(UPLO, N, WMAT(1, 1, 3), LDA, WMAT(1, 1, 4), LDA)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 5) = WMAT(I, J, 2)
      END DO
    END DO
    CALL ZTRSM('L', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 5), LDA)
    CALL ZTRSM('R', 'L', 'C', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 5), LDA)

    CALL FORM_T_FROM_F_LD(UPLO, N, WMAT(1, 1, 3), LDA, WMAT(1, 1, 5), LDA, WMAT(1, 1, 7), LDA)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 6) = WMAT(I, J, 7)
      END DO
    END DO
    CALL ZTRMM('L', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 6), LDA)

    CALL SCATTER_DL_FACTOR_L(UPLO, N, WMAT(1, 1, 6), LDA, WMAT(1, 1, 5), LDA, AD, LDA)
  ELSE
    CALL BUILD_UNIT_U_FROM_SYCONV(N, WMAT(1, 1, 3), LDA, WMAT(1, 1, 4), LDA)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 5) = WMAT(I, J, 2)
      END DO
    END DO
    CALL ZTRSM('L', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 5), LDA)
    CALL ZTRSM('R', 'U', 'C', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 5), LDA)

    CALL FORM_T_FROM_F_LD(UPLO, N, WMAT(1, 1, 3), LDA, WMAT(1, 1, 5), LDA, WMAT(1, 1, 7), LDA)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 6) = WMAT(I, J, 7)
      END DO
    END DO
    CALL ZTRMM('L', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 4), LDA, WMAT(1, 1, 6), LDA)

    DO J = 1, N
      DO I = 1, N
        WMAT(I, J, 7) = WMAT(J, I, 6)
      END DO
    END DO

    CALL SCATTER_DL_FACTOR_L(UPLO, N, WMAT(1, 1, 7), LDA, WMAT(1, 1, 5), LDA, AD, LDA)
  END IF

CONTAINS

  LOGICAL FUNCTION DHETRF_ONLY_1X1(NN, IPV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER :: K
    DHETRF_ONLY_1X1 = .TRUE.
    DO K = 1, NN
      IF (IPV(K) < 0) THEN
        DHETRF_ONLY_1X1 = .FALSE.
        RETURN
      END IF
    END DO
  END FUNCTION DHETRF_ONLY_1X1

  SUBROUTINE HETRF_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE HETRF_IPIV_TO_PERM

  SUBROUTINE APPLY_PERM_SYM(NN, SIN, LDS, PV, SOUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDS, LDO, PV(NN)
    COMPLEX*16, INTENT(IN) :: SIN(LDS, *)
    COMPLEX*16, INTENT(OUT) :: SOUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        SOUT(II, JJ) = SIN(PV(II), PV(JJ))
      END DO
    END DO
  END SUBROUTINE APPLY_PERM_SYM

  SUBROUTINE SYMM_DASAVE_TO_FULL(UP, NN, ADD, LDD, SFULL, LDF)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDD, LDF
    COMPLEX*16, INTENT(IN) :: ADD(LDD, *)
    COMPLEX*16, INTENT(OUT) :: SFULL(LDF, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II > JJ) THEN
            SFULL(II, JJ) = ADD(II, JJ)
          ELSE IF (II == JJ) THEN
            SFULL(II, JJ) = CMPLX(DBLE(ADD(II, II)), 0.0d0, 8)
          ELSE
            SFULL(II, JJ) = DCONJG(ADD(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II < JJ) THEN
            SFULL(II, JJ) = ADD(II, JJ)
          ELSE IF (II == JJ) THEN
            SFULL(II, JJ) = CMPLX(DBLE(ADD(II, II)), 0.0d0, 8)
          ELSE
            SFULL(II, JJ) = DCONJG(ADD(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE SYMM_DASAVE_TO_FULL

  SUBROUTINE BUILD_UNIT_L_FROM_SYCONV(UP, NN, AC, LDA2, LMAT, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDL
    COMPLEX*16, INTENT(IN) :: AC(LDA2, *)
    COMPLEX*16, INTENT(OUT) :: LMAT(LDL, *)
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
  END SUBROUTINE BUILD_UNIT_L_FROM_SYCONV

  SUBROUTINE FORM_T_FROM_F_LD(UP, NN, AC, LDA2, F, LDF, T, LDT)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDF, LDT
    COMPLEX*16, INTENT(IN) :: AC(LDA2, *), F(LDF, *)
    COMPLEX*16, INTENT(OUT) :: T(LDT, *)
    INTEGER :: II, JJ
    COMPLEX*16 :: DJ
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
        IF (ABS(DJ) < 1.0d-300) DJ = CMPLX(1.0d-300, 0.0d0, 8)
        DO II = JJ + 1, NN
          T(II, JJ) = F(II, JJ) / DJ
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = CMPLX(1.0d-300, 0.0d0, 8)
        DO II = 1, JJ - 1
          T(II, JJ) = F(II, JJ) / DJ
        END DO
      END DO
    END IF
  END SUBROUTINE FORM_T_FROM_F_LD

  SUBROUTINE BUILD_UNIT_U_FROM_SYCONV(NN, AC, LDA2, UMAT, LDU)
    INTEGER, INTENT(IN) :: NN, LDA2, LDU
    COMPLEX*16, INTENT(IN) :: AC(LDA2, *)
    COMPLEX*16, INTENT(OUT) :: UMAT(LDU, *)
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
  END SUBROUTINE BUILD_UNIT_U_FROM_SYCONV

  SUBROUTINE SCATTER_DL_FACTOR_L(UP, NN, DLMAT, LDD, F, LDF, ADD, LAD)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDD, LDF, LAD
    COMPLEX*16, INTENT(IN) :: DLMAT(LDD, *), F(LDF, *)
    COMPLEX*16, INTENT(OUT) :: ADD(LAD, *)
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
  END SUBROUTINE SCATTER_DL_FACTOR_L

END SUBROUTINE ZHETRF_D
