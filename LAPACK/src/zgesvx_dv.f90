!  ZGESVX_DV: Vector forward — one ZGESVX(FACT='N'), then ZGETRS per direction.
!  Requires scratch WORK(4*N), IWORK(N), FERR/BERR, R/C, EQUED (LAPACK contract).
!
!  =====================================================================
SUBROUTINE ZGESVX_DV(FACT, TRANS, N, NRHS, A, AD, LDA, AF, LDAF, IPIV, EQUED, R, C, &
    B, BD, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT, TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  CHARACTER(1), INTENT(INOUT) :: EQUED
  INTEGER, INTENT(INOUT) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: RWORK(*)
  DOUBLE COMPLEX, INTENT(INOUT) :: A(LDA, *), AF(LDAF, *), B(LDB, *), WORK(*)
  DOUBLE COMPLEX, INTENT(IN) :: ad(NDIR, LDA, N)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(NDIR, LDB, NRHS)
  DOUBLE COMPLEX, INTENT(INOUT) :: X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: R(*), C(*), FERR(*), BERR(*)
  DOUBLE PRECISION, INTENT(OUT) :: RCOND

  INTEGER :: I, J, K, IDIR, INFO_RS
  DOUBLE COMPLEX :: BTMP(LDB, NRHS)

  EXTERNAL :: ZGESVX, ZGETRS

  CALL ZGESVX(FACT, TRANS, N, NRHS, A, LDA, AF, LDAF, IPIV, EQUED, R, C, B, LDB, X, LDX, &
      RCOND, FERR, BERR, WORK, RWORK, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = bd(IDIR, I, K)
      END DO
    END DO

    IF (TRANS == 'N' .OR. TRANS == 'n') THEN
      DO K = 1, NRHS
        DO I = 1, N
          DO J = 1, N
            BTMP(I, K) = BTMP(I, K) - ad(IDIR, I, J) * X(J, K)
          END DO
        END DO
      END DO
    ELSE IF (TRANS == 'T' .OR. TRANS == 't') THEN
      DO K = 1, NRHS
        DO J = 1, N
          DO I = 1, N
            BTMP(J, K) = BTMP(J, K) - ad(IDIR, I, J) * X(I, K)
          END DO
        END DO
      END DO
    ELSE IF (TRANS == 'C' .OR. TRANS == 'c') THEN
      DO K = 1, NRHS
        DO J = 1, N
          DO I = 1, N
            BTMP(J, K) = BTMP(J, K) - CONJG(ad(IDIR, I, J)) * X(I, K)
          END DO
        END DO
      END DO
    ELSE
      INFO = -12
      RETURN
    END IF

    CALL ZGETRS(TRANS, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF

    DO K = 1, NRHS
      DO I = 1, N
        bd(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO
END SUBROUTINE ZGESVX_DV
