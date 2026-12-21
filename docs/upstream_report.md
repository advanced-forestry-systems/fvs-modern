# Upstream Change Report (2026-12-21)

## FVS Core (27 new commits)

* `5fa2d247` 2026-12-15 Staging (#108)
* `5d725206` 2026-12-04 Staging (#105)
* `5315d09e` 2026-11-21 Staging (#103)
* `c2105365` 2026-10-28 Remove delay notice from README
* `1866f7ba` 2026-10-28 Staging (#83)
* `5c81fcc2` 2026-10-13 Add notice for temporary delay on GitHub responses
* `b76704fb` 2026-09-10 September 2026 Release (#68) (#69)
* `a17ee972` 2026-08-11 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `5a14ee5b` 2026-08-11 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `644fce8a` 2026-08-11 Merge branch 'development' of https://github.com/USDAForestService/ForestVegetat
* `55031462` 2026-08-11 git ignore file
* `7048505d` 2026-08-11 Diaz build updates (#136)
* `ba71d30e` 2026-08-11 updated .gitignore file
* `58f1b2a4` 2026-06-30 Build clean up (#135)
* `1cdc1412` 2026-06-26 Merge branch 'open-staging' into open-main
* `ecfb4456` 2026-06-26 Merge remote-tracking branch 'open-source/development' into open-staging
* `79e1b257` 2026-06-05 Fiavbc warning adjustment (#126)
* `3ba07316` 2026-05-26 Corrected handling of species that use CR and UT height growth relationships and
* `abe179c7` 2026-04-24 Fiavbc nfs fix (#124)
* `60c3adeb` 2026-04-17 Loccode update (#123)
* `58a97520` 2026-04-06 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `339ea4eb` 2026-04-06 Merge branch 'development' of https://github.com/USDAForestService/ForestVegetat
* `66a5e14e` 2026-03-06 Sdi reporting update (#118)
* `b183c10f` 2025-11-06 Staging (#54)
* `fd6314c5` 2025-11-06 Development (#53)
* `c3f0dc4a` 2025-11-06 Merge branch 'development' of https://code.fs.usda.gov/forest-service/ForestVege
* `fb409325` 2025-11-06 Correction to NVEL commit link.

## FVS Interface (29 new commits)

* `2534e90f` 2026-12-15 Staging (#59)
* `71d3151e` 2026-12-15 Staging (#57)
* `e22c939d` 2026-12-04 Staging (#54)
* `a42ce573` 2026-11-21 Staging (#52)
* `e8b6c1d5` 2026-11-09 Staging (#42)
* `2500600d` 2026-10-28 Remove temporary notice about GitHub response delay
* `4a7acb76` 2026-10-19 Staging (#40)
* `cb70f82f` 2026-10-13 Add notice for delays in response to issues and PRs
* `5e46bd30` 2026-09-10 Staging (#35)
* `7b608f82` 2026-08-14 Correcting an introduced bug (#117) (#32) (#33)
* `92dc046a` 2026-07-24 Merge branch 'main' of https://github.com/USDAForestService/ForestVegetationSimu
* `8ac125f2` 2026-07-24 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `46ba5ebf` 2026-07-24 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `bddad002` 2026-07-24 Merge branch 'development' of https://github.com/USDAForestService/ForestVegetat
* `1eb8b8e8` 2026-07-24 Updated R Requirements and added no staging directive to description file (#116)
* `b05aa0c1` 2026-06-26 Merge remote-tracking branch 'origin/staging'
* `8b7d0a29` 2026-06-26 Merge remote-tracking branch 'open-source/development' into open-staging
* `7b211441` 2026-06-05 Location code update (#111)
* `6302f488` 2026-06-05 Merge branch 'development' of https://code.fs.usda.gov/forest-service/ForestVege
* `6ea8c8eb` 2026-06-05 Midgard pr30 (#110)
* `82249866` 2026-06-05 Update HiGY.R
* `254f4ffc` 2026-06-05 Midgard pr26 (#109)
* `57b9aa3a` 2026-04-06 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `0d326baa` 2026-04-06 Merge branch 'development' of https://github.com/USDAForestService/ForestVegetat
* `d3a605c7` 2026-03-06 Dm graph updates (#102)
* `afa0428e` 2026-02-23 Acd v12 3 5 (#100)
* `09af8ce3` 2026-02-20 Acd v12 3 5 (#99)
* `4d9e3c30` 2025-09-30 Merge branch 'staging' of https://github.com/USDAForestService/ForestVegetationS
* `83b9f486` 2025-09-30 Merge branch 'development' of https://github.com/USDAForestService/ForestVegetat

## Potential Patch Conflicts

* `5d725206` modifies **base/errgro.f** (patched in fvs-modern)
* `5d725206` modifies **base/volkey.f** (patched in fvs-modern)
* `5d725206` modifies **vbase/initre.f** (patched in fvs-modern)
* `5315d09e` modifies **vbase/initre.f** (patched in fvs-modern)
* `b76704fb` modifies **vbase/initre.f** (patched in fvs-modern)
* `a17ee972` modifies **base/errgro.f** (patched in fvs-modern)
* `a17ee972` modifies **base/main.f** (patched in fvs-modern)
* `a17ee972` modifies **vbase/initre.f** (patched in fvs-modern)
* `644fce8a` modifies **base/errgro.f** (patched in fvs-modern)
* `644fce8a` modifies **base/main.f** (patched in fvs-modern)
* `644fce8a` modifies **vbase/initre.f** (patched in fvs-modern)
* `7048505d` modifies **base/main.f** (patched in fvs-modern)
* `58f1b2a4` modifies **base/errgro.f** (patched in fvs-modern)
* `58f1b2a4` modifies **base/main.f** (patched in fvs-modern)
* `58f1b2a4` modifies **vbase/initre.f** (patched in fvs-modern)
* `1cdc1412` modifies **base/errgro.f** (patched in fvs-modern)
* `1cdc1412` modifies **vbase/initre.f** (patched in fvs-modern)
* `ecfb4456` modifies **base/errgro.f** (patched in fvs-modern)
* `ecfb4456` modifies **vbase/initre.f** (patched in fvs-modern)
* `79e1b257` modifies **vbase/initre.f** (patched in fvs-modern)
* `abe179c7` modifies **base/errgro.f** (patched in fvs-modern)
* `abe179c7` modifies **vbase/initre.f** (patched in fvs-modern)
* `58a97520` modifies **base/errgro.f** (patched in fvs-modern)
* `58a97520` modifies **vbase/initre.f** (patched in fvs-modern)
* `339ea4eb` modifies **base/errgro.f** (patched in fvs-modern)
* `339ea4eb` modifies **vbase/initre.f** (patched in fvs-modern)
* `66a5e14e` modifies **base/errgro.f** (patched in fvs-modern)
* `66a5e14e` modifies **vbase/initre.f** (patched in fvs-modern)

Manual review required before sync.
