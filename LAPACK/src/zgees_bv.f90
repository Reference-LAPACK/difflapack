! ZGEES_BV
SUBROUTINE ZGEES_BV(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n), w(*), vs(ldvs, *)
  COMPLEX*16, INTENT(IN) :: wd(ndir, n), vsd(ndir, ldvs, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(n), rworkd(ndir, n)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select
  COMPLEX*16, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :)
  COMPLEX*16, ALLOCATABLE :: work_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_tmp(:)
  INTEGER :: i, j, ii, jj, idir, info_d
  LOGICAL :: LSAME, use_vs
  COMPLEX*16 :: ci
  DOUBLE PRECISION :: vjp_re, vjp_im
  EXTERNAL :: ZGEES, ZGEES_D, LSAME

  info = 0
  ci = DCMPLX(0.0D0, 1.0D0)
  use_vs = LSAME(jobvs, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n))
  ALLOCATE(work_tmp(lwork), rwork_tmp(n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL ZGEES(jobvs, sort, select, n, ac, n, sdim, w, vs, ldvs, work, lwork, rwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, work_tmp, rwork_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = DCMPLX(0.0D0, 0.0D0)
      END DO
    END DO
    DO jj = 1, n
      DO ii = 1, n
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(i, j) = DCMPLX(0.0D0, 0.0D0)
          END DO
        END DO
        adb(ii, jj) = DCMPLX(1.0D0, 0.0D0)
        work_tmp(1:lwork) = workd(idir, 1:lwork)
        rwork_tmp(1:n) = rworkd(idir, 1:n)
        CALL ZGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, work, work_tmp, lwork, rwork, rwork_tmp, bwork, info_d)
        workd(idir, 1:lwork) = work_tmp(1:lwork)
        rworkd(idir, 1:n) = rwork_tmp(1:n)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, work_tmp, rwork_tmp)
          RETURN
        END IF
        vjp_re = 0.0D0
        DO i = 1, n
          vjp_re = vjp_re + DBLE(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vs) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_re = vjp_re + DBLE(CONJG(vsd(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(i, j) = DCMPLX(0.0D0, 0.0D0)
          END DO
        END DO
        adb(ii, jj) = ci
        work_tmp(1:lwork) = workd(idir, 1:lwork)
        rwork_tmp(1:n) = rworkd(idir, 1:n)
        CALL ZGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, work, work_tmp, lwork, rwork, rwork_tmp, bwork, info_d)
        workd(idir, 1:lwork) = work_tmp(1:lwork)
        rworkd(idir, 1:n) = rwork_tmp(1:n)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, work_tmp, rwork_tmp)
          RETURN
        END IF
        vjp_im = 0.0D0
        DO i = 1, n
          vjp_im = vjp_im + DBLE(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vs) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_im = vjp_im + DBLE(CONJG(vsd(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        ad(idir, ii, jj) = DCMPLX(vjp_re, vjp_im)
      END DO
    END DO
  END DO
  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, work_tmp, rwork_tmp)
END SUBROUTINE ZGEES_BV
