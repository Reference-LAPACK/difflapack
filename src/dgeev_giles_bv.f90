! DGEEV_BV
SUBROUTINE DGEEV_BV(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, n, lda), wr(*), wi(*), vl(ldvl, *), vr(ldvr, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(ndir, n), wid(ndir, n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION, ALLOCATABLE :: ac(:, :), adb(:, :), wrc(:), wic(:), wrcd(:), wicd(:), vlc(:, :), vrc(:, :), vlcd(:, :), vrcd(:, :)
  INTEGER :: i, j, ii, jj, idir, info_d
  LOGICAL :: LSAME, use_vl, use_vr
  EXTERNAL :: DGEEV, DGEEV_D, LSAME

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')
  ALLOCATE(ac(n, n), adb(n, n), wrc(n), wic(n), wrcd(n), wicd(n), vlc(n, n), vrc(n, n), vlcd(n, n), vrcd(n, n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO
  CALL DGEEV(jobvl, jobvr, n, ac, n, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd)
    RETURN
  END IF
  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = 0.0D0
      END DO
    END DO
    DO jj = 1, n
      DO ii = 1, n
        DO j = 1, n
          DO i = 1, n
            ac(i, j) = a(i, j)
            adb(j, i) = 0.0D0
          END DO
        END DO
        adb(jj, ii) = 1.0D0
        CALL DGEEV_D(jobvl, jobvr, n, ac, adb, n, wrc, wrcd, wic, wicd, vlc, vlcd, n, vrc, vrcd, n, work, workd(idir, 1), lwork, info_d)
        IF (info_d /= 0) THEN
          info = info_d
          DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd)
          RETURN
        END IF
        ad(idir, ii, jj) = 0.0D0
        DO i = 1, n
          ad(idir, ii, jj) = ad(idir, ii, jj) + wrd(idir, i) * wrcd(i) + wid(idir, i) * wicd(i)
        END DO
        IF (use_vl) THEN
          DO j = 1, n
            DO i = 1, n
              ad(idir, ii, jj) = ad(idir, ii, jj) + vld(idir, i, j) * vlcd(i, j)
            END DO
          END DO
        END IF
        IF (use_vr) THEN
          DO j = 1, n
            DO i = 1, n
              ad(idir, ii, jj) = ad(idir, ii, jj) + vrd(idir, i, j) * vrcd(i, j)
            END DO
          END DO
        END IF
      END DO
    END DO
  END DO
  DEALLOCATE(ac, adb, wrc, wic, wrcd, wicd, vlc, vrc, vlcd, vrcd)
END SUBROUTINE DGEEV_BV
