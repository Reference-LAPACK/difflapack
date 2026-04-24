! DSYEVX_B: Reverse-mode adjoint for DSYEVX (full spectrum m = n only).
SUBROUTINE DSYEVX_B(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, il, iu
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVX, DSYMM_EIG_GILES_REVERSE_CORE, LSAME, DLACPY
  DOUBLE PRECISION, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    RETURN
  END IF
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
  CALL DSYEVX(jobz, range, uplo, n, ALOCAL, N, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -2
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)
  DEALLOCATE(ALOCAL)
END SUBROUTINE DSYEVX_B
