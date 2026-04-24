!  ZHPEVX_BV: Vector reverse for ZHPEVX (JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE ZHPEVX_BV(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, &
     rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, il, iu, ldz, lwork, ndir
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX*16, INTENT(IN) :: ap(*)
  COMPLEX*16, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHPEVX, ZHEMM_EIG_GILES_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: aplocal(:), abar(:, :)
  INTEGER :: idir, k, np, info_core, j, i

  info = 0
  m = 0
  np = n * (n + 1) / 2
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(aplocal(np))
  aplocal(1:np) = ap(1:np)

  CALL ZHPEVX(jobz, range, uplo, n, aplocal, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -3
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  DO idir = 1, ndir
    CALL ZHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), ldz, abar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(abar, aplocal)
      RETURN
    END IF
    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          apbar(idir, k) = abar(i, j)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          apbar(idir, k) = abar(i, j)
          k = k + 1
        END DO
      END DO
    END IF
  END DO

  DEALLOCATE(abar, aplocal)
END SUBROUTINE ZHPEVX_BV
