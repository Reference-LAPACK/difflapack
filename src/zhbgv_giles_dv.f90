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

  INTEGER :: idir
  COMPLEX*16, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  DOUBLE PRECISION :: wd_tmp(n)
  EXTERNAL :: ZHBGV_D, ZLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  CALL ZLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL ZLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (lwork == -1) THEN
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL ZHBGV_D(itype, jobz, uplo, n, kd, ab, abd(1, 1, 1), ldab, bb, bbd(1, 1, 1), ldbb, &
        w, wd_tmp, work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    wd(1, 1:n) = wd_tmp(1:n)
    DEALLOCATE(ab_base, bb_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL ZLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL ZHBGV_D(itype, jobz, uplo, n, kd, ab, abd(idir, 1, 1), ldab, bb, bbd(idir, 1, 1), ldbb, &
        w, wd_tmp, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), info)
    wd(idir, 1:n) = wd_tmp(1:n)
  END DO
  DEALLOCATE(ab_base, bb_base)

END SUBROUTINE ZHBGV_DV
