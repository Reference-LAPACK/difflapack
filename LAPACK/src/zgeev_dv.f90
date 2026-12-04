!  ZGEEV_DV: vector forward mode — restore A before each ZGEEV_D (ZGEEV destroys A).
!
!  =====================================================================
SUBROUTINE ZGEEV_DV(jobvl, jobvr, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  ! TODO: Implement left eigenvector derivatives, see Giles (2008), Sec. 6.

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(ndir, n, lda)
  COMPLEX*16, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, n), vld(ndir, ldvl, n)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, n), vrd(ndir, ldvr, n)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LWORK), ndir)

  INTEGER :: idir, i, j
  COMPLEX*16, ALLOCATABLE :: a_base(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:, :), vld_tmp(:, :), vrd_tmp(:, :)
  COMPLEX*16 :: wd_tmp(n)
  EXTERNAL :: ZGEEV_D, ZLACPY

  ALLOCATE(a_base(lda, n))
  ALLOCATE(ad_tmp(n, lda), vld_tmp(ldvl, n), vrd_tmp(ldvr, n))
  CALL ZLACPY('A', n, n, a, lda, a_base, lda)
  IF (LWORK == -1) THEN
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(1, i, j)
      END DO
    END DO
    CALL ZGEEV_D(jobvl, jobvr, n, a, ad_tmp, lda, w, wd_tmp, vl, vld_tmp, ldvl, &
         vr, vrd_tmp, ldvr, work, workd(1, 1), lwork, rwork, rworkd(1, 1), info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvl
        vld(1, i, j) = vld_tmp(i, j)
      END DO
      DO i = 1, ldvr
        vrd(1, i, j) = vrd_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', n, n, a_base, lda, a, lda)
    DO j = 1, lda
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL ZGEEV_D(jobvl, jobvr, n, a, ad_tmp, lda, w, wd_tmp, vl, vld_tmp, ldvl, &
         vr, vrd_tmp, ldvr, work, workd(1, idir), lwork, rwork, rworkd(1, idir), info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldvl
        vld(idir, i, j) = vld_tmp(i, j)
      END DO
      DO i = 1, ldvr
        vrd(idir, i, j) = vrd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(a_base, ad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE ZGEEV_DV
