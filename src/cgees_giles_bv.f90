! CGEES_BV
SUBROUTINE CGEES_BV(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, n, lda), w(*), vs(ldvs, *)
  COMPLEX, INTENT(IN) :: wd(ndir, n), vsd(ndir, ldvs, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(n), rworkd(ndir, n)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select
  COMPLEX, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :)
  INTEGER :: i, j, ii, jj, idir, info_d
  LOGICAL :: LSAME, use_vs
  COMPLEX :: ci
  REAL :: vjp_re, vjp_im
  EXTERNAL :: CGEES, CGEES_D, LSAME

  info = 0
  ci = CMPLX(0.0E0, 1.0E0)
  use_vs = LSAME(jobvs, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL CGEES(jobvs, sort, select, n, ac, n, sdim, w, vs, ldvs, work, lwork, rwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd)
    RETURN
  END IF
  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = CMPLX(0.0E0, 0.0E0)
      END DO
    END DO
    DO jj = 1, n
      DO ii = 1, n
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(j, i) = CMPLX(0.0E0, 0.0E0)
          END DO
        END DO
        adb(jj, ii) = CMPLX(1.0E0, 0.0E0)
        CALL CGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), bwork, info_d)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd)
          RETURN
        END IF
        vjp_re = 0.0E0
        DO i = 1, n
          vjp_re = vjp_re + REAL(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vs) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_re = vjp_re + REAL(CONJG(vsd(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(j, i) = CMPLX(0.0E0, 0.0E0)
          END DO
        END DO
        adb(jj, ii) = ci
        CALL CGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), bwork, info_d)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd)
          RETURN
        END IF
        vjp_im = 0.0E0
        DO i = 1, n
          vjp_im = vjp_im + REAL(CONJG(wd(idir, i)) * wcd(i))
        END DO
        IF (use_vs) THEN
          DO j = 1, n
            DO i = 1, n
              vjp_im = vjp_im + REAL(CONJG(vsd(idir, i, j)) * vlcd(i, j))
            END DO
          END DO
        END IF
        ad(idir, ii, jj) = CMPLX(vjp_re, vjp_im)
      END DO
    END DO
  END DO
  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd)
END SUBROUTINE CGEES_BV
