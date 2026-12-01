!  ZHETRF_B: Reverse mode for ZHETRF (1×1 pivots only, frozen permutation).
!
!  L D L^T: T̄ = L^T dL̄, F̄_ij = T̄_ij/D_j (i>j), dB̄ = L^{-T} F̄ L^{-1}.
!  U D U^T: T̄ = U^T dŪ, F̄_ij = T̄_ij/D_j (i<j), dB̄ = U^{-T} F̄ U^{-1}.
!  Then Ā_full(a,b) = dB̄(invp(a), invp(b)) and symmetrize to the stored triangle of A.
!
!  WMAT(LDA,N,6), E(N).  On exit A is unchanged; ADB is cotangent on input A (triangle).
!  =====================================================================
SUBROUTINE ZHETRF_B(UPLO, N, A, ADB, LDA, IPIV, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: ADB(LDA, *)
  COMPLEX*16, ALLOCATABLE :: WMAT(:, :, :)
  COMPLEX*16, ALLOCATABLE :: E(:)

  EXTERNAL :: ZSYCONV, ZTRSM, ZGEMM

  INTEGER :: I, J, PIV(N), INV(N)
  LOGICAL :: ISLOW
  COMPLEX*16, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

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

  IF (.NOT. DHEB_ONLY_1X1(N, IPIV)) THEN
    INFO = -303
    DEALLOCATE(WMAT, E)
    RETURN
  END IF

  DO J = 1, N
    DO I = 1, N
      WMAT(I, J, 1) = A(I, J)
    END DO
  END DO
  CALL ZSYCONV(UPLO, 'C', N, WMAT(1, 1, 1), LDA, IPIV, E, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(WMAT, E)
    RETURN
  END IF

  ISLOW = (UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l')
  IF (ISLOW) THEN
    CALL HETRB_BUILD_UNIT_L(UPLO, N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 2), LDA)
  ELSE
    CALL HETRB_BUILD_UNIT_U(N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 2), LDA)
  END IF

  CALL HETRB_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  DO I = 1, N
    INV(PIV(I)) = I
  END DO

  CALL HETRB_UNPACK_FACTOR_BAR(UPLO, N, ADB, LDA, WMAT(1, 1, 3), LDA)

  CALL ZGEMM('C', 'N', N, N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 3), LDA, ZERO, &
       WMAT(1, 1, 4), LDA)

  CALL HETRB_FORM_FBAR(UPLO, N, WMAT(1, 1, 1), LDA, WMAT(1, 1, 4), LDA, ADB, LDA, &
       WMAT(1, 1, 5), LDA)

  IF (ISLOW) THEN
    CALL ZTRSM('L', 'L', 'C', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
    CALL ZTRSM('R', 'L', 'N', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
  ELSE
    CALL ZTRSM('L', 'U', 'C', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
    CALL ZTRSM('R', 'U', 'N', 'U', N, N, ONE, WMAT(1, 1, 2), LDA, WMAT(1, 1, 5), LDA)
  END IF

  DO J = 1, N
    DO I = 1, N
      WMAT(I, J, 6) = WMAT(INV(I), INV(J), 5)
    END DO
  END DO

  CALL HETRB_SYM_PROJECT(UPLO, N, WMAT(1, 1, 6), LDA, ADB, LDA)

  DEALLOCATE(WMAT, E)

CONTAINS

  LOGICAL FUNCTION DHEB_ONLY_1X1(NN, IPV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER :: K
    DHEB_ONLY_1X1 = .TRUE.
    DO K = 1, NN
      IF (IPV(K) < 0) THEN
        DHEB_ONLY_1X1 = .FALSE.
        RETURN
      END IF
    END DO
  END FUNCTION DHEB_ONLY_1X1

  SUBROUTINE HETRB_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE HETRB_IPIV_TO_PERM

  SUBROUTINE HETRB_BUILD_UNIT_L(UP, NN, AC, LDA2, LMAT, LDL)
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
  END SUBROUTINE HETRB_BUILD_UNIT_L

  SUBROUTINE HETRB_BUILD_UNIT_U(NN, AC, LDA2, UMAT, LDU)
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
  END SUBROUTINE HETRB_BUILD_UNIT_U

  SUBROUTINE HETRB_UNPACK_FACTOR_BAR(UP, NN, ADIN, LAD, DLBAR, LDB)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LAD, LDB
    COMPLEX*16, INTENT(IN) :: ADIN(LAD, *)
    COMPLEX*16, INTENT(OUT) :: DLBAR(LDB, *)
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
  END SUBROUTINE HETRB_UNPACK_FACTOR_BAR

  SUBROUTINE HETRB_FORM_FBAR(UP, NN, AC, LDA2, TBAR, LDT, ADIN, LAD, FB, LFB)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDA2, LDT, LAD, LFB
    COMPLEX*16, INTENT(IN) :: AC(LDA2, *), TBAR(LDT, *), ADIN(LAD, *)
    COMPLEX*16, INTENT(OUT) :: FB(LFB, *)
    INTEGER :: II, JJ
    COMPLEX*16 :: DJ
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
        IF (ABS(DJ) < 1.0d-300) DJ = CMPLX(1.0d-300, 0.0d0, 8)
        DO II = JJ + 1, NN
          FB(II, JJ) = TBAR(II, JJ) / DJ
        END DO
        FB(JJ, JJ) = ADIN(JJ, JJ)
      END DO
    ELSE
      DO JJ = 1, NN
        DJ = AC(JJ, JJ)
        IF (ABS(DJ) < 1.0d-300) DJ = CMPLX(1.0d-300, 0.0d0, 8)
        DO II = 1, JJ - 1
          FB(II, JJ) = TBAR(II, JJ) / DJ
        END DO
        FB(JJ, JJ) = ADIN(JJ, JJ)
      END DO
    END IF
  END SUBROUTINE HETRB_FORM_FBAR

  SUBROUTINE HETRB_SYM_PROJECT(UP, NN, HFULL, LDH, ADD, LAD)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDH, LAD
    COMPLEX*16, INTENT(IN) :: HFULL(LDH, *)
    COMPLEX*16, INTENT(OUT) :: ADD(LAD, *)
    LOGICAL :: LSLOC
    INTEGER :: II, JJ
    COMPLEX*16, PARAMETER :: H = (0.5d0, 0.0d0)
    COMPLEX*16 :: S
    LSLOC = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    IF (LSLOC) THEN
      DO JJ = 1, NN
        DO II = JJ + 1, NN
          S = H * (HFULL(II, JJ) + DCONJG(HFULL(JJ, II)))
          ADD(II, JJ) = S
        END DO
        ADD(JJ, JJ) = CMPLX(DBLE(HFULL(JJ, JJ)), 0.0d0, 8)
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, JJ - 1
          S = H * (HFULL(II, JJ) + DCONJG(HFULL(JJ, II)))
          ADD(II, JJ) = S
        END DO
        ADD(JJ, JJ) = CMPLX(DBLE(HFULL(JJ, JJ)), 0.0d0, 8)
      END DO
    END IF
  END SUBROUTINE HETRB_SYM_PROJECT

END SUBROUTINE ZHETRF_B
