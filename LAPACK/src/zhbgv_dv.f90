!  ZHBGV_DV: vector forward mode — restore AB and BB before each ZHBGV_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE ZHBGV_DV(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd,  work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd, ndir
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  COMPLEX*16, INTENT(INOUT) :: abd(ndir, ldab, n)
  COMPLEX*16, INTENT(IN) :: bbd(ndir, ldbb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(ndir, n)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LWORK), ndir)

  INTEGER :: idir, ii, jj
  COMPLEX*16, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  COMPLEX*16, ALLOCATABLE :: abd_tmp(:, :), bbd_tmp(:, :)
  DOUBLE PRECISION :: wd_tmp(n)
  EXTERNAL :: ZHBGV_D, ZLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  ALLOCATE(abd_tmp(ldab, n), bbd_tmp(ldbb, n))
  CALL ZLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL ZLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (lwork == -1) THEN
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO jj = 1, n
      DO ii = 1, ldab
        abd_tmp(ii, jj) = abd(1, ii, jj)
      END DO
      DO ii = 1, ldbb
        bbd_tmp(ii, jj) = bbd(1, ii, jj)
      END DO
    END DO
    CALL ZHBGV_D(itype, jobz, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        w, wd_tmp, work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO jj = 1, n
      DO ii = 1, ldab
        abd(1, ii, jj) = abd_tmp(ii, jj)
      END DO
    END DO
    DEALLOCATE(ab_base, bb_base, abd_tmp, bbd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO jj = 1, n
      DO ii = 1, ldab
        abd_tmp(ii, jj) = abd(idir, ii, jj)
      END DO
      DO ii = 1, ldbb
        bbd_tmp(ii, jj) = bbd(idir, ii, jj)
      END DO
    END DO
    CALL ZHBGV_D(itype, jobz, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        w, wd_tmp, work, workd(1, idir), lwork, rwork, rworkd(1, idir), info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO jj = 1, n
      DO ii = 1, ldab
        abd(idir, ii, jj) = abd_tmp(ii, jj)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_base, bb_base, abd_tmp, bbd_tmp)

END SUBROUTINE ZHBGV_DV
