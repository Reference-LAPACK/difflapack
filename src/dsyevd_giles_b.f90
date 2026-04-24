! DSYEVD_B: Reverse-mode adjoint for DSYEVD.
SUBROUTINE DSYEVD_B(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, liwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVD, DSYMM_EIG_GILES_REVERSE_CORE, LSAME, DLACPY
  DOUBLE PRECISION, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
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
  CALL DSYEVD(jobz, uplo, n, ALOCAL, N, w, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL DLACPY('A', n, n, ALOCAL, n, z, ldz)
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)
  DEALLOCATE(ALOCAL)
END SUBROUTINE DSYEVD_B
