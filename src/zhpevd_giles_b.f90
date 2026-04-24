! ZHPEVD_B: reverse-mode adjoint for ZHPEVD (Hermitian packed divide & conquer).
! Supported: JOBZ='V' only.
SUBROUTINE ZHPEVD_B(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, lrwork, liwork
  INTEGER, INTENT(OUT) :: info

  COMPLEX*16, INTENT(INOUT) :: ap(*)
  COMPLEX*16, INTENT(OUT) :: apbar(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ldz, *)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHPEVD, ZHEMM_EIG_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  COMPLEX*16, ALLOCATABLE :: ad_full(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = (0.0D0, 0.0D0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  CALL ZHPEVD(jobz, uplo, n, ap, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) RETURN

  ALLOCATE(ad_full(n, n))
  ad_full = (0.0D0, 0.0D0)
  CALL ZHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ad_full)
    RETURN
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO i = 1, j
        apbar(k) = ad_full(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = j, n
        apbar(k) = ad_full(i, j)
        k = k + 1
      END DO
    END DO
  END IF

  DEALLOCATE(ad_full)
END SUBROUTINE ZHPEVD_B

