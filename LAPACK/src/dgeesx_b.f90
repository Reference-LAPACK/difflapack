SUBROUTINE DGEESX_B(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                    wr, wrd, wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                    work, workd, lwork, iwork, liwork, bwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint via Sylvester equation, see Kao & Hennequin (2020), Eqs. 10-11.
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, liwork
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vs(ldvs, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vsd(ldvs, *)
  INTEGER :: iwork(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), adb(:,:), wr_tmp(:), wi_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: wrd_tmp(:), wid_tmp(:), vlc(:,:), vlcd(:,:), wk(:)
  INTEGER, ALLOCATABLE :: iwk(:)
  INTEGER :: i, j, ii, jj, info_d
  LOGICAL :: LSAME, use_vs
  DOUBLE PRECISION :: vjp, rconde_tmp, rcondv_tmp
  EXTERNAL :: DGEESX, DGEESX_D, LSAME

  info = 0
  use_vs = LSAME(jobvs, 'V')

  ALLOCATE(ac(n, n), adb(n, n), wr_tmp(n), wi_tmp(n), wrd_tmp(n), wid_tmp(n))
  ALLOCATE(vlc(n, n), vlcd(n, n), wk(lwork), iwk(liwork))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL DGEESX(jobvs, sort, select, sense, n, ac, n, sdim, wr, wi, vs, ldvs, &
              rconde, rcondv, wk, lwork, iwk, liwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk, iwk)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = 0.0D0
    END DO
  END DO

  DO jj = 1, n
    DO ii = 1, n
      DO j = 1, n
        DO i = 1, n
          ac(i, j) = a(i, j)
          adb(i, j) = 0.0D0
        END DO
      END DO
      adb(ii, jj) = 1.0D0

      CALL DGEESX_D(jobvs, sort, select, sense, n, ac, adb, n, sdim, wr_tmp, wrd_tmp, &
                    wi_tmp, wid_tmp, vlc, vlcd, n, rconde_tmp, rcondv_tmp, &
                    wk, workd, lwork, iwk, liwork, bwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk, iwk)
        RETURN
      END IF

      vjp = 0.0D0
      DO i = 1, n
        vjp = vjp + wrd(i) * wrd_tmp(i) + wid(i) * wid_tmp(i)
      END DO
      IF (use_vs) THEN
        DO j = 1, n
          DO i = 1, n
            vjp = vjp + vsd(i, j) * vlcd(i, j)
          END DO
        END DO
      END IF

      ad(ii, jj) = vjp
    END DO
  END DO

  DEALLOCATE(ac, adb, wr_tmp, wi_tmp, wrd_tmp, wid_tmp, vlc, vlcd, wk, iwk)
END SUBROUTINE DGEESX_B
