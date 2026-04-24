!  CHBGV_DV: vector forward mode — restore AB and BB before each CHBGV_D (primal destroys both).
!
!  =====================================================================
SUBROUTINE CHBGV_DV(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd,  work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd, ndir
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  COMPLEX, INTENT(INOUT) :: abd(ndir, ldab, n)
  COMPLEX, INTENT(IN) :: bbd(ndir, ldbb, n)
  REAL, INTENT(OUT) :: w(*), wd(ndir, n)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LWORK), ndir)

  INTEGER :: idir
  COMPLEX, ALLOCATABLE :: ab_base(:, :), bb_base(:, :)
  REAL :: wd_tmp(n)
  EXTERNAL :: CHBGV_D, CLACPY

  ALLOCATE(ab_base(ldab, n), bb_base(ldbb, n))
  CALL CLACPY('A', ldab, n, ab, ldab, ab_base, ldab)
  CALL CLACPY('A', ldbb, n, bb, ldbb, bb_base, ldbb)
  IF (lwork == -1) THEN
    CALL CLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL CLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL CHBGV_D(itype, jobz, uplo, n, kd, ab, abd(1, 1, 1), ldab, bb, bbd(1, 1, 1), ldbb, &
        w, wd_tmp, work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    wd(1, 1:n) = wd_tmp(1:n)
    DEALLOCATE(ab_base, bb_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL CLACPY('A', ldab, n, ab_base, ldab, ab, ldab)
    CALL CLACPY('A', ldbb, n, bb_base, ldbb, bb, ldbb)
    CALL CHBGV_D(itype, jobz, uplo, n, kd, ab, abd(idir, 1, 1), ldab, bb, bbd(idir, 1, 1), ldbb, &
        w, wd_tmp, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), info)
    wd(idir, 1:n) = wd_tmp(1:n)
  END DO
  DEALLOCATE(ab_base, bb_base)

END SUBROUTINE CHBGV_DV
