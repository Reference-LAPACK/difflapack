! ZHPEVX_B: reverse-mode adjoint for ZHPEVX (Hermitian packed expert driver).
! Supported: JOBZ='V', RANGE='A' only (full spectrum, m = n).
! Computes APBAR (packed adjoint of AP).
SUBROUTINE ZHPEVX_B(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, &
                     ldz, work, workd, rwork, rworkd, iwork, ifail, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, n, ldz
  INTEGER, INTENT(OUT) :: m, info

  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  COMPLEX*16, INTENT(INOUT) :: ap(*)
  COMPLEX*16, INTENT(OUT) :: apbar(*)

  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)

  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ldz, *)

  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHPEVX, ZHEMM_EIG_GILES_REVERSE_CORE, LSAME

  INTEGER :: k, i, j, info_core
  COMPLEX*16, ALLOCATABLE :: ad_full(:, :)

  info = 0
  m = 0
  apbar(1:n*(n+1)/2) = (0.0D0, 0.0D0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  CALL ZHPEVX(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z, ldz, &
              work, rwork, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -3
    RETURN
  END IF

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
END SUBROUTINE ZHPEVX_B

