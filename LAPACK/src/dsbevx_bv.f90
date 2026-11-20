!  DSBEVX_BV: Vector reverse for DSBEVX (JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE DSBEVX_BV(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldq, ldz, il, iu, lwork, ndir
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: ab(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(INOUT) :: q(ldq, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSBEVX, DSYMM_EIG_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ablocal(:, :), abar(:, :)
  INTEGER :: idir, j, i, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)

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

  CALL DSBEVX(jobz, range, uplo, n, kd, ablocal, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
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
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL DSYMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(abar, ablocal, wd_tmp, zd_tmp)
      RETURN
    END IF

    abd(idir, 1:ldab, 1:n) = 0.0d0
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
END SUBROUTINE DSBEVX_BV
