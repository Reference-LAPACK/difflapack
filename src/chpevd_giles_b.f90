! CHPEVD_B: reverse-mode adjoint for CHPEVD (Hermitian packed divide & conquer), single precision.
! Supported: JOBZ='V' only.
SUBROUTINE CHPEVD_B(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, lrwork, liwork
  INTEGER, INTENT(OUT) :: info

  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(OUT) :: apbar(*)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHPEVD, CHEMM_EIG_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  COMPLEX, ALLOCATABLE :: ad_full(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = (0.0E0, 0.0E0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  CALL CHPEVD(jobz, uplo, n, ap, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) RETURN

  ALLOCATE(ad_full(n, n))
  ad_full = (0.0E0, 0.0E0)
  CALL CHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, info_core)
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
END SUBROUTINE CHPEVD_B

