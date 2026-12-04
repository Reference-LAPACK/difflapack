SUBROUTINE CGEES_B(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, &
                   work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  COMPLEX, INTENT(OUT) :: ad(lda, *), w(*), vs(ldvs, *)
  COMPLEX, INTENT(IN) :: wd(*), vsd(ldvs, *)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX, ALLOCATABLE :: ac(:, :), adb(:, :), wtmp(:), wcd(:), vlc(:, :), vlcd(:, :), wk(:)
  REAL, ALLOCATABLE :: rwk(:)
  INTEGER :: i, j, ii, jj, info_d
  LOGICAL :: LSAME, use_vs
  COMPLEX :: ci
  REAL :: vjp_re, vjp_im
  EXTERNAL :: CGEES, CGEES_D, LSAME

  info = 0
  ci = CMPLX(0.0E0, 1.0E0)
  use_vs = LSAME(jobvs, 'V')

  ALLOCATE(ac(n, n), adb(n, n), wtmp(n), wcd(n), vlc(n, n), vlcd(n, n), wk(lwork), rwk(n))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL CGEES(jobvs, sort, select, n, ac, n, sdim, w, vs, ldvs, wk, lwork, rwk, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = CMPLX(0.0E0, 0.0E0)
    END DO
  END DO

  DO jj = 1, n
    DO ii = 1, n
      DO j = 1, n
        DO i = 1, n
          ac(i, j) = a(i, j)
          adb(i, j) = CMPLX(0.0E0, 0.0E0)
        END DO
      END DO
      adb(ii, jj) = CMPLX(1.0E0, 0.0E0)

      CALL CGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, &
                   wk, workd, lwork, rwk, rworkd, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
        RETURN
      END IF

      vjp_re = 0.0E0
      DO i = 1, n
        vjp_re = vjp_re + REAL(CONJG(wd(i)) * wcd(i))
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp_re = vjp_re + REAL(CONJG(vsd(i, j)) * vlcd(i, j))
          END DO
        END DO
      END IF

      DO j = 1, n
        DO i = 1, n
          ac(i, j) = a(i, j)
          adb(i, j) = CMPLX(0.0E0, 0.0E0)
        END DO
      END DO
      adb(ii, jj) = ci

      CALL CGEES_D(jobvs, sort, select, n, ac, adb, n, sdim, wtmp, wcd, vlc, vlcd, n, &
                   wk, workd, lwork, rwk, rworkd, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
        RETURN
      END IF

      vjp_im = 0.0E0
      DO i = 1, n
        vjp_im = vjp_im + REAL(CONJG(wd(i)) * wcd(i))
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp_im = vjp_im + REAL(CONJG(vsd(i, j)) * vlcd(i, j))
          END DO
        END DO
      END IF

      ad(ii, jj) = CMPLX(vjp_re, vjp_im)
    END DO
  END DO

  DEALLOCATE(ac, adb, wtmp, wcd, vlc, vlcd, wk, rwk)
END SUBROUTINE CGEES_B
