!  DSYTRF_B: Reverse mode for DSYTRF (1×1 pivots only, frozen permutation).
!
!  L D L^T: T̄ = L^T dL̄, F̄_ij = T̄_ij/D_j (i>j), dB̄ = L^{-T} F̄ L^{-1}.
!  U D U^T: T̄ = U^T dŪ, F̄_ij = T̄_ij/D_j (i<j), dB̄ = U^{-T} F̄ U^{-1}.
!  Then Ā_full(a,b) = dB̄(invp(a), invp(b)) and symmetrize to the stored triangle of A.
!
!  WMAT(LDA,N,6), E(N).  On exit A is unchanged; ADB is cotangent on input A (triangle).
!  =====================================================================
SUBROUTINE DSYTRF_B(UPLO, N, A, ADB, LDA, IPIV, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: A(LDA, *)
  DOUBLE PRECISION, INTENT(INOUT) :: ADB(LDA, *)
  DOUBLE PRECISION, ALLOCATABLE :: WMAT(:, :, :)
  DOUBLE PRECISION, ALLOCATABLE :: E(:)

  EXTERNAL :: DSYCONV, DTRSM, DGEMM

  INTEGER :: I, J, PIV(N), INV(N)
  LOGICAL :: ISLOW
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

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

  ALLOCATE(WMAT(LDA, N, 6), E(N))

  IF (.NOT. DSYB_ONLY_1X1(N, IPIV)) THEN
    INFO = -303
    DEALLOCATE(WMAT, E)
    RETURN
  END IF

  DO J = 1, N
    DO I = 1, N
      WMAT(I, J, 1) = A(I, J)
    END DO
  END DO
  CALL DSYCONV(UPLO, 'C', N, WMAT(1, 1, 1), LDA, IPIV, E, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(WMAT, E)
    RETURN
  END IF

  ISLOW = (UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')
  IF (ISLOW) THEN
    CALL SYTRB_BUILD_UNIT_L(UPLO, N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 2), LDA)
  ELSE
    CALL SYTRB_BUILD_UNIT_U(N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 2), LDA)
  END IF

  CALL SYTRB_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  DO I = 1, N
    INV(PIV(I)) = I
  END DO

  CALL SYTRB_UNPACK_FACTOR_BAR(UPLO, N, ADB, LDA, WMAT(1, 1, 3), LDA)

  CALL DGEMM('T', 'N', N, N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 3), LDA, ZERO, &
       WMAT(1, 1, 4), LDA)

  CALL SYTRB_FORM_FBAR(UPLO, N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 4), LDA, ADB, LDA, &
       WMAT(1, 1, 5), LDA)

  IF (ISLOW) THEN
    CALL DTRSM('L', 'L', 'T', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
    CALL DTRSM('R', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
  ELSE
    CALL DTRSM('L', 'U', 'T', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
    CALL DTRSM('R', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
  END IF

  DO J = 1, N
    DO I = 1, N
      WMAT(I, J, 6) = WMAT(INV(I), INV(J), 5)
    END DO
  END DO

  CALL SYTRB_SYM_PROJECT(UPLO, N, WMAT(1, 1, 6), LDA, ADB, LDA)

  DEALLOCATE(WMAT, E)

CONTAINS

  LOGICAL FUNCTION DSYB_ONLY_1X1(NN, IPV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER :: K
    DSYB_ONLY_1X1 = .TRUE.
    DO K = 1, NN
      IF (IPV(K) < 0) THEN
        DSYB_ONLY_1X1 = .FALSE.
        RETURN
      END IF
    END DO
  END FUNCTION DSYB_ONLY_1X1

  SUBROUTINE SYTRB_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE SYTRB_IPIV_TO_PERM

  SUBROUTINE SYTRB_BUILD_UNIT_L(UP, NN, AC, LDA2, LMAT, LDL)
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
  END SUBROUTINE SYTRB_BUILD_UNIT_L

  SUBROUTINE SYTRB_BUILD_UNIT_U(NN, AC, LDA2, UMAT, LDU)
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
  END SUBROUTINE SYTRB_BUILD_UNIT_U

  SUBROUTINE SYTRB_UNPACK_FACTOR_BAR(UP, NN, ADIN, LAD, DLBAR, LDB)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LAD, LDB
    DOUBLE PRECISION, INTENT(IN) :: ADIN(LAD, *)
    DOUBLE PRECISION, INTENT(OUT) :: DLBAR(LDB, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        DLBAR(II, JJ) = 0.0d0
      END DO
    END DO
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = JJ + 1, NN
          DLBAR(II, JJ) = ADIN(II, JJ)
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ - 1
          DLBAR(II, JJ) = ADIN(II, JJ)
        END DO
      END DO
    END IF
  END SUBROUTINE SYTRB_UNPACK_FACTOR_BAR

  SUBROUTINE SYTRB_FORM_FBAR(UP, NN, AC, LDA2, TBAR, LDT, ADIN, LAD, FB, LFB)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDT, LAD, LFB
    DOUBLE PRECISION, INTENT(IN) :: AC(LDA2, *), TBAR(LDT, *), ADIN(LAD, *)
    DOUBLE PRECISION, INTENT(OUT) :: FB(LFB, *)
    INTEGER :: II, JJ
    DOUBLE PRECISION :: DJ
    LOGICAL :: LSLOC
    DO JJ = 1, NN
      DO II = 1, NN
        FB(II, JJ) = 0.0d0
      END DO
    END DO
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = SIGN(1.0d-300, DJ)
        DO II = JJ + 1, NN
          FB(II, JJ) = TBAR(II, JJ) / DJ
        END DO
        FB(JJ, JJ) = ADIN(JJ, JJ)
      END DO
    ELSE
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = SIGN(1.0d-300, DJ)
        DO II = 1, JJ - 1
          FB(II, JJ) = TBAR(II, JJ) / DJ
        END DO
        FB(JJ, JJ) = ADIN(JJ, JJ)
      END DO
    END IF
  END SUBROUTINE SYTRB_FORM_FBAR

  SUBROUTINE SYTRB_SYM_PROJECT(UP, NN, HFULL, LDH, ADD, LAD)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDH, LAD
    DOUBLE PRECISION, INTENT(IN) :: HFULL(LDH, *)
    DOUBLE PRECISION, INTENT(OUT) :: ADD(LAD, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    DOUBLE PRECISION, PARAMETER :: H = 0.5d0
    DOUBLE PRECISION :: S
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = JJ + 1, NN
          S = H * (HFULL(II, JJ) + HFULL(JJ, II))
          ADD(II, JJ) = S
        END DO
        ADD(JJ, JJ) = HFULL(JJ, JJ)
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ - 1
          S = H * (HFULL(II, JJ) + HFULL(JJ, II))
          ADD(II, JJ) = S
        END DO
        ADD(JJ, JJ) = HFULL(JJ, JJ)
      END DO
    END IF
  END SUBROUTINE SYTRB_SYM_PROJECT

END SUBROUTINE DSYTRF_B
