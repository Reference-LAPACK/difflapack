!  DGETRI_BV: Vector reverse mode for Y = inv(A) w.r.t. factorized input (packed LU).
!
!  Same as NDIR independent DGETRI_B, sharing the same LU factors and inv(A).
!  Require LWORK >= MAX(1,N) for DGETRI (same as LAPACK).
!  =====================================================================
SUBROUTINE DGETRI_BV(N, A, ADB, LDA, IPIV, WORK, LWORK, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, NDIR, LWORK
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: WORK(*)
  DOUBLE PRECISION, INTENT(INOUT) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: adb(NDIR, LDA, N)
  DOUBLE PRECISION, ALLOCATABLE :: AFAC(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: Y(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: WTMP(:, :), ABAR(:, :), C(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: L(:, :), U(:, :), LUT(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: adb_dir(:, :)
  INTEGER, ALLOCATABLE :: PIV(:)

  INTEGER :: IDIR, I, J
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, MONE = -1.0d0, ZERO = 0.0d0

  EXTERNAL :: DGEMM, DGETRI

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF
  IF (LWORK < MAX(1, N)) THEN
    INFO = -7
    RETURN
  END IF

  ALLOCATE(AFAC(LDA, N), Y(LDA, N))
  ALLOCATE(WTMP(LDA, N), ABAR(LDA, N), C(LDA, N))
  ALLOCATE(L(LDA, N), U(LDA, N), LUT(LDA, N))
  ALLOCATE(PIV(N))
  ALLOCATE(adb_dir(LDA, N))

  DO J = 1, N
    DO I = 1, N
      AFAC(I, J) = A(I, J)
    END DO
  END DO
  CALL GETRIBV_IPIV_TO_PERM(N, IPIV, PIV)
  CALL GETRIBV_BUILD_LU(N, AFAC, LDA, L, LDA, U, LDA)

  CALL DGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(AFAC, Y, WTMP, ABAR, C, L, U, LUT, PIV)
    RETURN
  END IF
  DO J = 1, N
    DO I = 1, N
      Y(I, J) = A(I, J)
    END DO
  END DO

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        adb_dir(I, J) = adb(IDIR, I, J)
      END DO
    END DO

    CALL DGEMM('T', 'N', N, N, N, ONE, Y, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL DGEMM('N', 'T', N, N, N, MONE, WTMP, LDA, Y, LDA, ZERO, ABAR, LDA)

    CALL GETRIBV_APPLY_PERM_ROWS(N, ABAR, LDA, PIV, C, LDA)
    CALL DGEMM('N', 'T', N, N, N, ONE, C, LDA, U, LDA, ZERO, WTMP, LDA)
    CALL DGEMM('T', 'N', N, N, N, ONE, L, LDA, C, LDA, ZERO, LUT, LDA)
    CALL GETRIBV_PACK_LU_BAR(N, WTMP, LDA, LUT, LDA, adb_dir, LDA)
    DO J = 1, N
      DO I = 1, N
        adb(IDIR, I, J) = adb_dir(I, J)
      END DO
    END DO
  END DO

  DEALLOCATE(AFAC, Y, WTMP, ABAR, C, L, U, LUT, PIV, adb_dir)

CONTAINS

  SUBROUTINE GETRIBV_IPIV_TO_PERM(NN, IPV, PV)
    INTEGER, INTENT(IN) :: NN, IPV(*)
    INTEGER, INTENT(OUT) :: PV(NN)
    INTEGER :: I, K, J, T
    DO I = 1, NN
      PV(I) = I
    END DO
    DO K = 1, NN
      J = IPV(K)
      IF (J /= K) THEN
        T = PV(K)
        PV(K) = PV(J)
        PV(J) = T
      END IF
    END DO
  END SUBROUTINE GETRIBV_IPIV_TO_PERM

  SUBROUTINE GETRIBV_APPLY_PERM_ROWS(NN, X, LDX, PV, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDX, LDO, PV(NN)
    DOUBLE PRECISION, INTENT(IN) :: X(LDX, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        OUT(I, J) = X(PV(I), J)
      END DO
    END DO
  END SUBROUTINE GETRIBV_APPLY_PERM_ROWS

  SUBROUTINE GETRIBV_BUILD_LU(NN, AF, LDAF, LOUT, LDL, UOUT, LDU)
    INTEGER, INTENT(IN) :: NN, LDAF, LDL, LDU
    DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *)
    DOUBLE PRECISION, INTENT(OUT) :: LOUT(LDL, *), UOUT(LDU, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        LOUT(I, J) = 0.0d0
        UOUT(I, J) = 0.0d0
      END DO
    END DO
    DO J = 1, NN
      DO I = 1, NN
        IF (I > J) THEN
          LOUT(I, J) = AF(I, J)
        ELSEIF (I == J) THEN
          LOUT(I, J) = 1.0d0
          UOUT(I, J) = AF(I, J)
        ELSE
          UOUT(I, J) = AF(I, J)
        END IF
      END DO
    END DO
  END SUBROUTINE GETRIBV_BUILD_LU

  SUBROUTINE GETRIBV_PACK_LU_BAR(NN, LBAR, LDL, UBAR, LDU, OUT, LDO)
    INTEGER, INTENT(IN) :: NN, LDL, LDU, LDO
    DOUBLE PRECISION, INTENT(IN) :: LBAR(LDL, *), UBAR(LDU, *)
    DOUBLE PRECISION, INTENT(OUT) :: OUT(LDO, *)
    INTEGER :: I, J
    DO J = 1, NN
      DO I = 1, NN
        IF (I > J) THEN
          OUT(I, J) = LBAR(I, J)
        ELSE
          OUT(I, J) = UBAR(I, J)
        END IF
      END DO
    END DO
  END SUBROUTINE GETRIBV_PACK_LU_BAR

END SUBROUTINE DGETRI_BV
