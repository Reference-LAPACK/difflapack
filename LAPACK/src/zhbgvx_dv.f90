!  ZHBGVX_DV: vector forward mode — restore AB and BB before each ZHBGVX_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE ZHBGVX_DV(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, liwork, iwork, iworkd, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, ldz, lwork, liwork, n, kd, il, iu, ndir
  INTEGER, INTENT(OUT) :: m
  CHARACTER(LEN=1), INTENT(IN) :: range
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  COMPLEX*16, INTENT(INOUT) :: abd(ndir, ldab, n)
  COMPLEX*16, INTENT(IN) :: bbd(ndir, ldbb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ndir, ldz, n)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*), iworkd(MAX(1, LIWORK), ndir), ifail(*)

  INTEGER :: idir, i, j
  COMPLEX*16, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  COMPLEX*16, ALLOCATABLE :: abd_tmp(:, :), bbd_tmp(:, :)
  DOUBLE PRECISION :: wd_tmp(n)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)
  EXTERNAL :: ZHBGVX_D, ZLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  ALLOCATE(abd_tmp(ldab, n), bbd_tmp(ldbb, n))
  CALL ZLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL ZLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  ALLOCATE(zd_tmp(ldz, n))
  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(1, i, j)
      END DO
      DO i = 1, ldbb
        bbd_tmp(i, j) = bbd(1, i, j)
      END DO
    END DO
    CALL ZHBGVX_D(itype, jobz, range, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        vl, vu, il, iu, abstol, m, w, wd_tmp, z, zd_tmp, ldz, &
        work, workd(1, 1), lwork, liwork, iwork, iworkd(1, 1), ifail, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldz
        zd(1, i, j) = zd_tmp(i, j)
      END DO
      DO i = 1, ldab
        abd(1, i, j) = abd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(ab_base, bb_base, abd_tmp, bbd_tmp)
    DEALLOCATE(zd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
      DO i = 1, ldbb
        bbd_tmp(i, j) = bbd(idir, i, j)
      END DO
    END DO
    CALL ZHBGVX_D(itype, jobz, range, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        vl, vu, il, iu, abstol, m, w, wd_tmp, z, zd_tmp, ldz, &
        work, workd(1, idir), lwork, liwork, iwork, iworkd(1, idir), ifail, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldz
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
      DO i = 1, ldab
        abd(idir, i, j) = abd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_base, bb_base, abd_tmp, bbd_tmp)
  DEALLOCATE(zd_tmp)

END SUBROUTINE ZHBGVX_DV
