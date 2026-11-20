!  DSBGVD_DV: vector forward mode — restore AB and BB before each DSBGVD_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE DSBGVD_DV(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd,  work, workd, lwork, iwork, iworkd, liwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, liwork, n, kd, ndir
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  DOUBLE PRECISION, INTENT(INOUT) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: bbd(ndir, ldbb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*), iworkd(MAX(1, LIWORK), ndir)

  INTEGER :: idir, ii, jj
  DOUBLE PRECISION, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: abd_tmp(:, :), bbd_tmp(:, :)
  DOUBLE PRECISION :: wd_tmp(n)
  EXTERNAL :: DSBGVD_D, DLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  ALLOCATE(abd_tmp(ldab, n), bbd_tmp(ldbb, n))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL DLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    CALL DLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL DLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO jj = 1, n
      DO ii = 1, ldab
        abd_tmp(ii, jj) = abd(1, ii, jj)
      END DO
      DO ii = 1, ldbb
        bbd_tmp(ii, jj) = bbd(1, ii, jj)
      END DO
    END DO
    CALL DSBGVD_D(itype, jobz, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        w, wd_tmp, work, workd(1, 1), lwork, iwork, iworkd(1, 1), liwork, info)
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
    CALL DLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL DLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    DO jj = 1, n
      DO ii = 1, ldab
        abd_tmp(ii, jj) = abd(idir, ii, jj)
      END DO
      DO ii = 1, ldbb
        bbd_tmp(ii, jj) = bbd(idir, ii, jj)
      END DO
    END DO
    CALL DSBGVD_D(itype, jobz, uplo, n, kd, ab, abd_tmp, ldab, bb, bbd_tmp, ldbb, &
        w, wd_tmp, work, workd(1, idir), lwork, iwork, iworkd(1, idir), liwork, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO jj = 1, n
      DO ii = 1, ldab
        abd(idir, ii, jj) = abd_tmp(ii, jj)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_base, bb_base, abd_tmp, bbd_tmp)

END SUBROUTINE DSBGVD_DV
