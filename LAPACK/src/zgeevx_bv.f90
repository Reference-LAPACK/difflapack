! ZGEEVX_BV
SUBROUTINE ZGEEVX_BV(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, &
    ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint formula, see Giles (2008), Sec. 6.
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n), w(*), vl(ldvl, *), vr(ldvr, *)
  COMPLEX*16, INTENT(IN) :: wd(ndir, n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), abnrm, rconde(*), rcondv(*)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(2*n), rworkd(ndir, 2*n)
  COMPLEX*16, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :), vrc(:, :), vrcd(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: sc(:), rcde(:), rcdv(:)
  DOUBLE PRECISION :: abnrmc
  INTEGER :: i, j, ii, jj, idir, iloc, ihic, info_d
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: ci
  DOUBLE PRECISION :: vjp_re, vjp_im
  EXTERNAL :: ZGEEVX, ZGEEVX_D, LSAME

  info = 0
  ilo = 0
  ihi = 0
  ci = DCMPLX(0.0D0, 1.0D0)
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n), vrc(n, n), vrcd(n, n), sc(n), rcde(n), rcdv(n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL ZGEEVX(balanc, jobvl, jobvr, sense, n, ac, n, w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, sc, rcde, rcdv)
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
        CALL ZGEEVX_D(balanc, jobvl, jobvr, sense, n, ac, adb, n, wtmp, wcd, vlc, vlcd, n, vrc, vrcd, n, &
            iloc, ihic, sc, abnrmc, rcde, rcdv, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), info_d)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, sc, rcde, rcdv)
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
        CALL ZGEEVX_D(balanc, jobvl, jobvr, sense, n, ac, adb, n, wtmp, wcd, vlc, vlcd, n, vrc, vrcd, n, &
            iloc, ihic, sc, abnrmc, rcde, rcdv, work, workd(idir, 1), lwork, rwork, rworkd(idir, 1), info_d)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, sc, rcde, rcdv)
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
  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, vrc, vrcd, sc, rcde, rcdv)
END SUBROUTINE ZGEEVX_BV
