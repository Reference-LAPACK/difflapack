! ZHEGVD_B: reverse-mode adjoint for ZHEGVD, ITYPE=1 (A x = lambda B x), JOBZ='V'.
SUBROUTINE ZHEGVD_B(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, lrwork, liwork
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *), zd(ldz, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *), bd(ldb, *), z(ldz, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHEGVD, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME, ZLACPY

  COMPLEX*16, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, info_core

  info = 0
  IF (itype /= 1) THEN; info = -1; RETURN; END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN; info = -2; RETURN; END IF

  ALLOCATE(alocal(n, n), blocal(n, n))

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = DCONJG(a(j, i))
          blocal(i, j) = DCONJG(b(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = DCONJG(a(j, i))
          blocal(i, j) = DCONJG(b(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL ZHEGVD(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, &
               rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      z(i, j) = alocal(i, j)
    END DO
  END DO

  CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb, info_core)
  IF (info_core /= 0) info = info_core

  DEALLOCATE(alocal, blocal)
END SUBROUTINE ZHEGVD_B
