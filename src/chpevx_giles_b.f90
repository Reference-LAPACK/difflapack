! CHPEVX_B: reverse-mode adjoint for CHPEVX (Hermitian packed expert driver).
! Supported: JOBZ='V', RANGE='A' only (full spectrum, m = n).
! Computes APBAR (packed adjoint of AP).
SUBROUTINE CHPEVX_B(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, &
                     ldz, work, workd, rwork, rworkd, iwork, ifail, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, n, ldz
  INTEGER, INTENT(OUT) :: m, info

  REAL, INTENT(IN) :: abstol, vl, vu
  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(OUT) :: apbar(*)

  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)

  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)

  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHPEVX, CHEMM_EIG_GILES_REVERSE_CORE, LSAME

  INTEGER :: k, i, j, info_core
  COMPLEX, ALLOCATABLE :: ad_full(:, :)

  info = 0
  m = 0
  apbar(1:n*(n+1)/2) = (0.0E0, 0.0E0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  CALL CHPEVX(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z, ldz, &
              work, rwork, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -3
    RETURN
  END IF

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
END SUBROUTINE CHPEVX_B

