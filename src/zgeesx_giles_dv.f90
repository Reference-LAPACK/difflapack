!  ZGEESX_DV: vector forward mode — restore A before each ZGEESX_D.
!
!  =====================================================================
SUBROUTINE ZGEESX_DV(jobvs, sort, select, sense, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(ndir, n, lda)
  COMPLEX*16, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: vs(ldvs, n), vsd(ndir, ldvs, n)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LWORK), ndir)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  INTEGER :: idir
  COMPLEX*16, ALLOCATABLE :: a_base(:, :)
  EXTERNAL :: ZGEESX_D, ZLACPY

  ALLOCATE(a_base(lda, n))
  CALL ZLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    CALL ZGEESX_D(jobvs, sort, select, sense, n, a, ad(1, 1, 1), lda, sdim, w, wd(1, 1), &
         vs, vsd(1, 1, 1), ldvs, rconde, rcondv, work, workd(1, 1), lwork, rwork, rworkd(1, 1), bwork, info)
    DEALLOCATE(a_base)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    CALL ZGEESX_D(jobvs, sort, select, sense, n, a, ad(idir, 1, 1), lda, sdim, w, wd(idir, 1), &
         vs, vsd(idir, 1, 1), ldvs, rconde, rcondv, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), bwork, info)
  END DO
  DEALLOCATE(a_base)

END SUBROUTINE ZGEESX_DV
