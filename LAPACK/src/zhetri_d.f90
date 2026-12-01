!  ZHETRI_D: Forward-mode tangent for ZHETRI (Hermitian indefinite inverse via Bunch–Kaufman).
!
!  Primal (LAPACK): ZHETRI assumes A already holds ZSYTRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal ZSYTRF call).
!
!  Tangent of the LAPACK routine ZHETRI w.r.t. its factorized input:
!    - On entry A holds ZSYTRF factors (triangle per UPLO) and IPIV from ZSYTRF.
!    - AD holds the tangent of those factors (same packed layout as A: strict triangle + diagonal).
!    - IPIV is treated as fixed (discrete pivots); 2x2 blocks are not supported here.
!
!  We reconstruct dA from (L,D) and (dL,dD) in the permuted frame, then map back:
!    P*A*P^T = L*D*L^T  (or U*D*U^T)
!    d(PAP^T) = dL*D*L^T + L*dD*L^T + L*D*dL^T   (similarly for U)
!    d(A^{-1}) = -A^{-1} * dA * A^{-1}.
!
!  On exit A holds inv(A) in the triangle per UPLO, and AD is d(inv(A)) as a full Hermitian matrix.
!
!  Local scratch holds full dA and inv(A). WORK is ZHETRI workspace (length >= N).
!  =====================================================================
SUBROUTINE ZHETRI_D(UPLO, N, A, AD, LDA, IPIV, WORK, INFO)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, LDA
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(LDA, *)
  COMPLEX*16, ALLOCATABLE :: AFAC(:, :), DAFAC(:, :)
  COMPLEX*16, ALLOCATABLE :: WFULL(:, :), WTMP(:, :)
  COMPLEX*16, ALLOCATABLE :: LFULL(:, :), DLFULL(:, :)
  COMPLEX*16, ALLOCATABLE :: DBPERM(:, :), DAFULL(:, :), DAPERM(:, :)
  COMPLEX*16, ALLOCATABLE :: TMP(:, :)
  COMPLEX*16, ALLOCATABLE :: D(:), DD(:)
  INTEGER, ALLOCATABLE :: PIV(:), PINV(:)
  COMPLEX*16, INTENT(INOUT) :: WORK(*)

  COMPLEX*16, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: ZHETRI, ZGEMM

  INFO = 0
  IF (.NOT. ((UPLO .EQ. 'L') .OR. (UPLO .EQ. 'l') .OR. (UPLO .EQ. 'U') .OR. (UPLO .EQ. 'u'))) THEN
    INFO = -1
    RETURN
  END IF
  IF (N < 0) THEN
    INFO = -2
    RETURN
  END IF
  IF (LDA < MAX(1, N)) THEN
    INFO = -5
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(AFAC(LDA, N), DAFAC(LDA, N))
  CALL HETRI_COPY(N, A, LDA, AFAC, LDA)
  CALL HETRI_COPY(N, AD, LDA, DAFAC, LDA)

  ALLOCATE(WFULL(LDA, N), WTMP(LDA, N))
  ALLOCATE(LFULL(LDA, N), DLFULL(LDA, N))
  ALLOCATE(DBPERM(LDA, N), DAFULL(LDA, N), DAPERM(LDA, N))
  ALLOCATE(TMP(LDA, N))
  ALLOCATE(D(N), DD(N))
  ALLOCATE(PIV(N), PINV(N))

  CALL ZHETRI(UPLO, N, A, LDA, IPIV, WORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, DAFAC, WFULL, WTMP, LFULL, DLFULL, DBPERM, DAFULL, DAPERM, TMP, D, DD, PIV, PINV)
    RETURN
  END IF

  CALL HETRI_TRI_TO_FULL(UPLO, N, A, LDA, WFULL, LDA)

  CALL HETRI_IPIV_TO_PERM(UPLO, N, IPIV, PIV)
  CALL HETRI_INVERT_PERM(N, PIV, PINV)

  CALL HETRI_BUILD_UNIT_TRI(UPLO, N, AFAC, LDA, LFULL, LDA)
  CALL HETRI_BUILD_STRICT_TRI(UPLO, N, DAFAC, LDA, DLFULL, LDA)
  CALL HETRI_EXTRACT_D(N, AFAC, LDA, D)
  CALL HETRI_EXTRACT_D(N, DAFAC, LDA, DD)

  CALL HETRI_DBDLDT(UPLO, N, LFULL, LDA, D, DLFULL, LDA, DD, DBPERM, LDA, TMP, LDA)
  CALL APPLY_PERM_SYM(N, DBPERM, LDA, PINV, DAFULL, LDA)

  CALL ZGEMM('N', 'N', N, N, N, MONE, WFULL, LDA, DAFULL, LDA, ZERO, WTMP, LDA)
  CALL ZGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, WFULL, LDA, ZERO, AD, LDA)

  CALL HETRI_SYM_FULL(N, AD, LDA, WTMP, LDA)
  CALL HETRI_COPY(N, WTMP, LDA, AD, LDA)

  DEALLOCATE(AFAC, DAFAC, WFULL, WTMP, LFULL, DLFULL, DBPERM, DAFULL, DAPERM, TMP, D, DD, PIV, PINV)

CONTAINS

  SUBROUTINE HETRI_COPY(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX*16, INTENT(IN) :: X(LDX, *)
    COMPLEX*16, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = X(II, JJ)
      END DO
    END DO
  END SUBROUTINE HETRI_COPY

  SUBROUTINE HETRI_SYM_TO_FULL(UP, NN, ASYM, LDAA, AFULL, LDAF)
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
            AFULL(II, JJ) = DCONJG(ASYM(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            AFULL(II, JJ) = ASYM(II, JJ)
          ELSE
            AFULL(II, JJ) = DCONJG(ASYM(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE HETRI_SYM_TO_FULL

  SUBROUTINE HETRI_TRI_TO_FULL(UP, NN, TRI, LDT, FULL, LDF)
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
            FULL(II, JJ) = DCONJG(TRI(JJ, II))
          END IF
        END DO
      END DO
    ELSE
      DO JJ = 1, NN
        DO II = 1, NN
          IF (II <= JJ) THEN
            FULL(II, JJ) = TRI(II, JJ)
          ELSE
            FULL(II, JJ) = DCONJG(TRI(JJ, II))
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE HETRI_TRI_TO_FULL

  SUBROUTINE HETRI_SYM_FULL(NN, X, LDX, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO
    COMPLEX*16, INTENT(IN) :: X(LDX, *)
    COMPLEX*16, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: II, JJ
    DO JJ = 1, NN
      DO II = 1, NN
        OUT(II, JJ) = 0.5d0 * (X(II, JJ) + DCONJG(X(JJ, II)))
      END DO
    END DO
  END SUBROUTINE HETRI_SYM_FULL

  SUBROUTINE HETRI_EXTRACT_D(NN, AF, LDAF, DV)
    INTEGER, INTENT(IN) :: NN, LDAF
    COMPLEX*16, INTENT(IN) :: AF(LDAF, *)
    COMPLEX*16, INTENT(OUT) :: DV(NN)
    INTEGER :: I
    DO I = 1, NN
      DV(I) = AF(I, I)
    END DO
  END SUBROUTINE HETRI_EXTRACT_D

  SUBROUTINE HETRI_BUILD_UNIT_TRI(UP, NN, AF, LDAF, LF, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDL
    COMPLEX*16, INTENT(IN) :: AF(LDAF, *)
    COMPLEX*16, INTENT(OUT) :: LF(LDL, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        LF(I, J) = 0.0d0
      END DO
    END DO
    IF (ISLOW) THEN
      DO J = 1, NN
        LF(J, J) = 1.0d0
        DO I = J + 1, NN
          LF(I, J) = AF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        LF(J, J) = 1.0d0
        DO I = 1, J - 1
          LF(I, J) = AF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE HETRI_BUILD_UNIT_TRI

  SUBROUTINE HETRI_BUILD_STRICT_TRI(UP, NN, AF, LDAF, LF, LDL)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDAF, LDL
    COMPLEX*16, INTENT(IN) :: AF(LDAF, *)
    COMPLEX*16, INTENT(OUT) :: LF(LDL, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    DO J = 1, NN
      DO I = 1, NN
        LF(I, J) = 0.0d0
      END DO
    END DO
    IF (ISLOW) THEN
      DO J = 1, NN
        DO I = J + 1, NN
          LF(I, J) = AF(I, J)
        END DO
      END DO
    ELSE
      DO J = 1, NN
        DO I = 1, J - 1
          LF(I, J) = AF(I, J)
        END DO
      END DO
    END IF
  END SUBROUTINE HETRI_BUILD_STRICT_TRI

  SUBROUTINE HETRI_DBDLDT(UP, NN, L, LDL, DV, DL, LDDL, DDV, DB, LDB, WRK, LDW)
    CHARACTER, INTENT(IN) :: UP
    INTEGER, INTENT(IN) :: NN, LDL, LDDL, LDB, LDW
    COMPLEX*16, INTENT(IN) :: L(LDL, *), DV(NN), DL(LDDL, *), DDV(NN)
    COMPLEX*16, INTENT(OUT) :: DB(LDB, *), WRK(LDW, *)
    LOGICAL :: ISLOW
    INTEGER :: I, J
    COMPLEX*16, ALLOCATABLE :: LD(:, :), LDD(:, :), LDI(:, :), TMP2(:, :)
    EXTERNAL :: ZGEMM
    ISLOW = (UP .EQ. 'L') .OR. (UP .EQ. 'l')
    ALLOCATE(LD(LDW, NN), LDD(LDW, NN), LDI(LDW, NN), TMP2(LDW, NN))

    ! LD = L*D (scale columns)
    DO J = 1, NN
      DO I = 1, NN
        LD(I, J) = L(I, J) * DV(J)
        LDD(I, J) = L(I, J) * DDV(J)
        LDI(I, J) = DL(I, J) * DV(J)
      END DO
    END DO

    ! DB = dL*D*L^T + L*dD*L^T + L*D*dL^T
    CALL ZGEMM('N', 'C', NN, NN, NN, (1.0d0, 0.0d0), LDI, LDW, L, LDL, (0.0d0, 0.0d0), DB, LDB)
    CALL ZGEMM('N', 'C', NN, NN, NN, (1.0d0, 0.0d0), LDD, LDW, L, LDL, (1.0d0, 0.0d0), DB, LDB)
    CALL ZGEMM('N', 'C', NN, NN, NN, (1.0d0, 0.0d0), LD, LDW, DL, LDDL, (1.0d0, 0.0d0), DB, LDB)

    DEALLOCATE(LD, LDD, LDI, TMP2)
  END SUBROUTINE HETRI_DBDLDT

  SUBROUTINE HETRI_INVERT_PERM(NN, PV, PINV)
    INTEGER, INTENT(IN) :: NN, PV(NN)
    INTEGER, INTENT(OUT) :: PINV(NN)
    INTEGER :: I
    DO I = 1, NN
      PINV(PV(I)) = I
    END DO
  END SUBROUTINE HETRI_INVERT_PERM

  SUBROUTINE HETRI_IPIV_TO_PERM(UP, NN, IPV, PV)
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
  END SUBROUTINE HETRI_IPIV_TO_PERM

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

END SUBROUTINE ZHETRI_D
