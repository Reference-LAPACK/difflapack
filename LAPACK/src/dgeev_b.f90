SUBROUTINE DGEEV_B(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE
  ! TODO: Replace O(n^4) brute-force (forward-mode transposition) with analytical
  ! adjoint formula, see Giles (2008), Sec. 6.
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vl(ldvl, *), vr(ldvr, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vld(ldvl, *), vrd(ldvr, *)

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), adb(:,:), wrc(:), wic(:), wrcd(:), wicd(:), vlc(:, :), vrc(:, :), vlcd(:, :), vrcd(:, :), wk(:)
  INTEGER :: i, j, ii, jj, info_d
  LOGICAL :: LSAME, use_vl, use_vr
  EXTERNAL :: DGEEV, DGEEV_D, LSAME

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n,n), adb(n,n), wrc(n), wic(n), wrcd(n), wicd(n), vlc(n,n), vrc(n,n), vlcd(n,n), vrcd(n,n), wk(lwork))
  DO j = 1, n
    DO i = 1, n
      ac(i,j) = a(i,j)
    END DO
  END DO
  CALL DGEEV(jobvl, jobvr, n, ac, n, wr, wi, vl, ldvl, vr, ldvr, wk, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      ad(i,j) = 0.0D0
    END DO
  END DO

  DO jj = 1, n
    DO ii = 1, n
      DO j = 1, n
        DO i = 1, n
          ac(i,j) = a(i,j)
          adb(i,j) = 0.0D0
        END DO
      END DO
      adb(ii,jj) = 1.0D0

      CALL DGEEV_D(jobvl, jobvr, n, ac, adb, n, wrc, wrcd, wic, wicd, vlc, vlcd, n, vrc, vrcd, n, wk, workd, lwork, info_d)
      IF (info_d /= 0) THEN
        info = info_d
        DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk)
        RETURN
      END IF

      ad(ii,jj) = 0.0D0
      DO i = 1, n
        ad(ii,jj) = ad(ii,jj) + wrd( i) * wrcd(i) + wid( i) * wicd(i)
      END DO
      IF (use_vl) THEN
        DO j = 1, n
          DO i = 1, n
            ad(ii,jj) = ad(ii,jj) + vld(i, j) * vlcd(i,j)
          END DO
        END DO
      END IF
      IF (use_vr) THEN
        DO j = 1, n
          DO i = 1, n
            ad(ii,jj) = ad(ii,jj) + vrd(i, j) * vrcd(i,j)
          END DO
        END DO
      END IF
    END DO
  END DO

  DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd, wk)
END SUBROUTINE DGEEV_B

