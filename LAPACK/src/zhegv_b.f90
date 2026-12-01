! ZHEGV_B: reverse-mode adjoint for ZHEGV, ITYPE=1 (A x = lambda B x), full spectrum, JOBZ='V'.
SUBROUTINE ZHEGV_B(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
                   work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *)
  COMPLEX*16, INTENT(IN) :: b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ldz, *)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHEGV, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME, ZLACPY

  COMPLEX*16, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, info_core

  IF (itype /= 1) THEN
    info = -3
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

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

  CALL ZHEGV(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  CALL ZLACPY('A', n, n, alocal, n, z, ldz)

  CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb, info_core)

  DEALLOCATE(alocal, blocal)
END SUBROUTINE ZHEGV_B
