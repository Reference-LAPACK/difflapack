! ZGEEV_BV
SUBROUTINE ZGEEV_BV(jobvl, jobvr, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint formula, see Giles (2008), Sec. 6.
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n), w(*), vl(ldvl, *), vr(ldvr, *)
  COMPLEX*16, INTENT(IN) :: wd(ndir, n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(2*n), rworkd(ndir, 2*n)
  COMPLEX*16, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :), vrc(:, :), vrcd(:, :)
  COMPLEX*16, ALLOCATABLE :: work_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_tmp(:)
  INTEGER :: i, j, ii, jj, idir, info_d
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: ci
  DOUBLE PRECISION :: vjp_re, vjp_im
  EXTERNAL :: ZGEEV, ZGEEV_D, LSAME

  info = 0
  ci = DCMPLX(0.0D0, 1.0D0)
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n), vrc(n, n), vrcd(n, n))
  ALLOCATE(work_tmp(lwork), rwork_tmp(2*n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL ZGEEV(jobvl, jobvr, n, ac, n, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, work_tmp, rwork_tmp)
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
        rwork_tmp(1:2*n) = rworkd(idir, 1:2*n)
        CALL ZGEEV_D(jobvl, jobvr, n, ac, adb, n, wtmp, wcd, vlc, vlcd, n, vrc, vrcd, n, work, work_tmp, lwork, rwork, rwork_tmp, info_d)
        workd(idir, 1:lwork) = work_tmp(1:lwork)
        rworkd(idir, 1:2*n) = rwork_tmp(1:2*n)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, work_tmp, rwork_tmp)
          RETURN
        END IF
        vjp_re = 0.0D0
        DO i = 1, n
          vjp_re = vjp_re + DBLE(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vl) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_re = vjp_re + DBLE(CONJG(vld(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        IF (use_vr) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_re = vjp_re + DBLE(CONJG(vrd(idir, i, j)) * vrcd(i, j))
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
        rwork_tmp(1:2*n) = rworkd(idir, 1:2*n)
        CALL ZGEEV_D(jobvl, jobvr, n, ac, adb, n, wtmp, wcd, vlc, vlcd, n, vrc, vrcd, n, work, work_tmp, lwork, rwork, rwork_tmp, info_d)
        workd(idir, 1:lwork) = work_tmp(1:lwork)
        rworkd(idir, 1:2*n) = rwork_tmp(1:2*n)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, work_tmp, rwork_tmp)
          RETURN
        END IF
        vjp_im = 0.0D0
        DO i = 1, n
          vjp_im = vjp_im + DBLE(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vl) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_im = vjp_im + DBLE(CONJG(vld(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        IF (use_vr) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_im = vjp_im + DBLE(CONJG(vrd(idir, i, j)) * vrcd(i, j))
            END DO
          END DO
        END IF
        ad(idir, ii, jj) = DCMPLX(vjp_re, vjp_im)
      END DO
    END DO
  END DO
  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, work_tmp, rwork_tmp)
END SUBROUTINE ZGEEV_BV
