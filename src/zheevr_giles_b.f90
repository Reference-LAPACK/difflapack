! ZHEEVR_B: Reverse-mode adjoint for ZHEEVR (full spectrum m = n only).
SUBROUTINE ZHEEVR_B(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, lrwork, liwork, il, iu
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ldz, *)
  INTEGER, INTENT(OUT) :: isuppz(*)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHEEVR, ZHEMM_EIG_GILES_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core
  ALLOCATE(ALOCAL(N, N))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, N
      DO i = 1, N
        IF (i >= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = DCONJG(a(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, N
        IF (i <= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = DCONJG(a(j, i))
        END IF
      END DO
    END DO
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL ZHEEVR(jobz, range, uplo, n, ALOCAL, N, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -2
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL ZHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)
  DEALLOCATE(ALOCAL)
END SUBROUTINE ZHEEVR_B
