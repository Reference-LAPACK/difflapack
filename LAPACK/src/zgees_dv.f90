!  ZGEES_DV: vector forward mode — restore A before each ZGEES_D.
!
!  =====================================================================
SUBROUTINE ZGEES_DV(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement Schur vector derivatives via Sylvester equation
  ! (TP - PT = G - dT). Currently only eigenvalue derivatives are computed.

  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(ndir, n, lda)
  COMPLEX*16, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: vs(ldvs, n), vsd(ndir, ldvs, n)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LWORK), ndir)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  INTEGER :: idir, i, j
  COMPLEX*16, ALLOCATABLE :: a_base(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:, :), vsd_tmp(:, :)
  COMPLEX*16 :: wd_tmp(n)
  EXTERNAL :: ZGEES_D, ZLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(ad_tmp(n, lda), vsd_tmp(ldvs, n))
  CALL ZLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(1, i, j)
      END DO
    END DO
    CALL ZGEES_D(jobvs, sort, select, n, a, ad_tmp, lda, sdim, w, wd_tmp, &
         vs, vsd_tmp, ldvs, work, workd(1, 1), lwork, rwork, rworkd(1, 1), bwork, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(1, i, j) = vsd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(a_base, ad_tmp, vsd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL ZGEES_D(jobvs, sort, select, n, a, ad_tmp, lda, sdim, w, wd_tmp, &
         vs, vsd_tmp, ldvs, work, workd(1, idir), lwork, rwork, rworkd(1, idir), bwork, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(idir, i, j) = vsd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(a_base, ad_tmp, vsd_tmp)

END SUBROUTINE ZGEES_DV
