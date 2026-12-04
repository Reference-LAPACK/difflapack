!  CGEES_DV: vector forward mode — restore A before each CGEES_D.
!
!  =====================================================================
SUBROUTINE CGEES_DV(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement Schur vector derivatives via Sylvester equation
  ! (TP - PT = G - dT). Currently only eigenvalue derivatives are computed.

  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: vs(ldvs, n), vsd(ndir, ldvs, n)
  COMPLEX :: work(*), workd(ndir, MAX(1, LWORK))
  REAL :: rwork(*), rworkd(ndir, n)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  INTEGER :: idir
  COMPLEX, ALLOCATABLE :: a_base(:, :)
  COMPLEX, ALLOCATABLE :: ad_dir(:, :), vsd_dir(:, :)
  COMPLEX, ALLOCATABLE :: workd_dir(:)
  REAL, ALLOCATABLE :: rworkd_dir(:)
  COMPLEX, ALLOCATABLE :: wd_dir(:)
  EXTERNAL :: CGEES_D, CLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(ad_dir(lda, n), vsd_dir(ldvs, n))
  ALLOCATE(workd_dir(MAX(1, LWORK)), rworkd_dir(n))
  ALLOCATE(wd_dir(n))
  CALL CLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    ! Workspace query: use direction 1 as representative.
    ad_dir(:, :) = ad(1, :, :)
    CALL CGEES_D(jobvs, sort, select, n, a, ad_dir, lda, sdim, w, wd(1, 1), &
         vs, vsd_dir, ldvs, work, workd_dir, lwork, rwork, rworkd_dir, bwork, info)
    DEALLOCATE(a_base, ad_dir, vsd_dir, workd_dir, rworkd_dir, wd_dir)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    ad_dir(:, :) = ad(idir, :, :)
    workd_dir(:) = workd(idir, :)
    rworkd_dir(:) = rworkd(idir, :)
    CALL CGEES_D(jobvs, sort, select, n, a, ad_dir, lda, sdim, w, wd_dir, &
         vs, vsd_dir, ldvs, work, workd_dir, lwork, rwork, rworkd_dir, bwork, info)
    wd(idir, :) = wd_dir(:)
    vsd(idir, :, :) = vsd_dir(:, :)
    workd(idir, :) = workd_dir(:)
    rworkd(idir, :) = rworkd_dir(:)
  END DO
  DEALLOCATE(a_base, ad_dir, vsd_dir, workd_dir, rworkd_dir, wd_dir)

END SUBROUTINE CGEES_DV
