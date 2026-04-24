!  DSYEVR_B: Reverse-mode (adjoint) for DSYEVR (Giles 2008).
!
!  Primal: symmetric A = Z * diag(W) * Z^T with orthonormal Z.
!
!  Given cotangents WD on W and ZD on Z, with F(i,j) = 1/(λj - λi) for i≠j, 0 on diagonal:
!    G = Z^T * ZD,
!    S = diag(WD) + F ⊙ G   (off-diagonals only for F⊙G; diagonal of S is WD),
!    Ā_sym = Z * S * Z^T
!  then pack the symmetric adjoint into AD in UPLO storage (see DSYMM_EIG_GILES_REVERSE_CORE).
!
!  JOBZ must be 'V'.  Full spectrum only (M = N); subset (M < N) returns INFO = -2.
!
!  =====================================================================

SUBROUTINE DSYEVR_B( jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, &
                      wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info )
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, il, iu, ldz, liwork, lwork
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ldz, *)
  INTEGER, INTENT(OUT) :: isuppz(*)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)
  DOUBLE PRECISION, INTENT(INOUT) :: workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSYEVR, LSAME

  DOUBLE PRECISION, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core

  EXTERNAL :: DSYMM_EIG_GILES_REVERSE_CORE

  ALLOCATE(ALOCAL(N, N))

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, N
      DO i = 1, N
        IF (i >= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = a(j, i)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, N
        IF (i <= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = a(j, i)
        END IF
      END DO
    END DO
  END IF

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    DO j = 1, N
      DO i = 1, N
        ad(i, j) = 0.0D0
      END DO
    END DO
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL DSYEVR( jobz, range, uplo, n, ALOCAL, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
                isuppz, work, lwork, iwork, liwork, info )

  IF (info /= 0) THEN
    DO j = 1, N
      DO i = 1, N
        ad(i, j) = 0.0D0
      END DO
    END DO
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  IF (m /= n) THEN
    info = -2
    DO j = 1, N
      DO i = 1, N
        ad(i, j) = 0.0D0
      END DO
    END DO
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)

  DEALLOCATE(ALOCAL)

END SUBROUTINE DSYEVR_B
