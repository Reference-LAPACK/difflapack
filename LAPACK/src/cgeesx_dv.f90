!  CGEESX_DV: vector forward mode — restore A before each CGEESX_D.
!
!  =====================================================================
SUBROUTINE CGEESX_DV(jobvs, sort, select, sense, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement Schur vector derivatives via Sylvester equation
  ! (TP - PT = G - dT). Currently only eigenvalue derivatives are computed.

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  REAL, INTENT(OUT) :: rconde, rcondv
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: vs(ldvs, n), vsd(ndir, ldvs, n)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LWORK), ndir)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  INTEGER :: idir, i, j
  COMPLEX, ALLOCATABLE :: a_base(:, :)
  COMPLEX, ALLOCATABLE :: ad_dir(:, :), vsd_tmp(:, :)
  COMPLEX :: wd_tmp(n)
  EXTERNAL :: CGEESX_D, CLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(vsd_tmp(ldvs, n))
  CALL CLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    ALLOCATE(ad_dir(lda, n))
    DO j = 1, n
      DO i = 1, n
        ad_dir(i, j) = ad(1, i, j)
      END DO
    END DO
    CALL CGEESX_D(jobvs, sort, select, sense, n, a, ad_dir, lda, sdim, w, wd_tmp, &
         vs, vsd_tmp, ldvs, rconde, rcondv, work, workd(1, 1), lwork, rwork, rworkd(1, 1), bwork, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(1, i, j) = vsd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(ad_dir)
    DEALLOCATE(a_base, vsd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    ALLOCATE(ad_dir(lda, n))
    DO j = 1, n
      DO i = 1, n
        ad_dir(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL CGEESX_D(jobvs, sort, select, sense, n, a, ad_dir, lda, sdim, w, wd_tmp, &
         vs, vsd_tmp, ldvs, rconde, rcondv, work, workd(1, idir), lwork, rwork, rworkd(1, idir), bwork, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvs
        vsd(idir, i, j) = vsd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(ad_dir)
  END DO
  DEALLOCATE(a_base, vsd_tmp)

END SUBROUTINE CGEESX_DV
