!  ZHBEVX_BV: Vector reverse for ZHBEVX (JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE ZHBEVX_BV(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
     work, workd, rwork, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldq, ldz, il, iu, lwork, ndir
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX*16, INTENT(IN) :: ab(ldab, *)
  COMPLEX*16, INTENT(OUT) :: abd(ndir, ldab, n)
  COMPLEX*16, INTENT(INOUT) :: q(ldq, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHBEVX, ZHEMM_EIG_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: ablocal(:, :), abar(:, :)
  INTEGER :: idir, j, i, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  m = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(ablocal(ldab, n))
  ablocal(1:ldab, 1:n) = ab(1:ldab, 1:n)

  CALL ZHBEVX(jobz, range, uplo, n, kd, ablocal, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(ablocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -3
    DEALLOCATE(ablocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    DO j = 1, n
      DO i = 1, ldz
        zd_tmp(i, j) = zd(idir, i, j)
      END DO
    END DO
    CALL ZHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(abar, ablocal, wd_tmp, zd_tmp)
      RETURN
    END IF

    abd(idir, 1:ldab, 1:n) = (0.0d0, 0.0d0)
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          abd(idir, 1 + i - j, j) = abar(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          abd(idir, kd + 1 + i - j, j) = abar(i, j)
        END DO
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)

  DEALLOCATE(abar, ablocal)
END SUBROUTINE ZHBEVX_BV
