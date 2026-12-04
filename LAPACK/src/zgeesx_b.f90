SUBROUTINE ZGEESX_B(jobvs, sort, select, sense, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                    rconde, rcondv, work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *), w(*), vs(ldvs, *)
  COMPLEX*16, INTENT(IN) :: wd(*), vsd(ldvs, *)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX*16, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :), wk(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwk(:)
  INTEGER :: i, j, ii, jj, info_d
  LOGICAL :: LSAME, use_vs
  COMPLEX*16 :: ci
  DOUBLE PRECISION :: vjp_re, vjp_im, rconde0, rcondv0
  EXTERNAL :: ZGEESX, ZGEESX_D, LSAME

  info = 0
  ci = DCMPLX(0.0D0, 1.0D0)
  use_vs = LSAME(jobvs, 'V')

  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n), wk(lwork), rwk(n))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL ZGEESX(jobvs, sort, select, sense, n, ac, n, sdim, w, vs, ldvs, rconde, rcondv, &
              wk, lwork, rwk, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
    RETURN
  END IF
  rconde0 = rconde
  rcondv0 = rcondv

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = DCMPLX(0.0D0, 0.0D0)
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

      CALL ZGEESX_D(jobvs, sort, select, sense, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, &
                    rconde, rcondv, wk, workd, lwork, rwk, rworkd, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
        RETURN
      END IF

      vjp_re = 0.0D0
      DO i = 1, n
        vjp_re = vjp_re + DBLE(CONJG(wd(i)) * wcd(i))
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp_re = vjp_re + DBLE(CONJG(vsd(i, j)) * vlcd(i, j))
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

      CALL ZGEESX_D(jobvs, sort, select, sense, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, &
                    rconde, rcondv, wk, workd, lwork, rwk, rworkd, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
        RETURN
      END IF

      vjp_im = 0.0D0
      DO i = 1, n
        vjp_im = vjp_im + DBLE(CONJG(wd(i)) * wcd(i))
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp_im = vjp_im + DBLE(CONJG(vsd(i, j)) * vlcd(i, j))
          END DO
        END DO
      END IF

      ad(ii, jj) = DCMPLX(vjp_re, vjp_im)
    END DO
  END DO

  rconde = rconde0
  rcondv = rcondv0
  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
END SUBROUTINE ZGEESX_B
