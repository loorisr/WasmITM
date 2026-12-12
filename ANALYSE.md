# Analyse de WasmITM : bugs et améliorations

*Revue du dépôt au commit `c456ebf` (branche `main`), 12 décembre 2026.*
*Corrections appliquées le même jour : voir §6. Vérification des corrections et régressions corrigées : voir §7.*

## Résumé

Le cœur numérique est solide :
- `cargo test --release` passe (18 tests, dont les 5 cas officiels NTIA).
- `cargo clippy --all-targets` ne remonte aucun avertissement.
- Le modèle ITM (`crates/itm`) est un portage fidèle de la référence NTIA v1.3. Les optimisations (Δh avec indice, horizons sans division, `repeated_sub`) sont couvertes par des tests bit à bit.

Les problèmes se trouvent surtout **dans la couche navigateur** (`web/*.js`) : gestion des tuiles par worker, cache, concurrence entre requêtes. Le plus grave peut **fausser une carte de couverture sans aucun message d'erreur** (§1.1).

| # | Gravité | Sujet | Emplacement |
|---|---|---|---|
| 1.1 | **Haute** | Survol de la carte ou liaison pendant une couverture : des tuiles du worker 0 sont évincées, la couverture est calculée avec un terrain à 0 m | `web/worker.js:13-37`, `web/backend.js:179-190`, `web/app.js:672-688` |
| 1.2 | Moyenne | Une tuile non chargée vaut silencieusement 0 m (comme la mer) | `crates/itm-wasm/src/dem.rs:218-223` |
| 1.3 | Moyenne | Un HTTP 403/404 est mis en cache comme « mer », pour toujours | `web/tiles.js:344-347` |
| 1.4 | Moyenne | Tuiles d'une liaison prises sur l'emprise rectangulaire : une liaison de 1000 km en diagonale est refusée | `crates/itm-wasm/src/lib.rs:348-357`, `geo.rs:354` |
| 1.5 | Moyenne | Le simple survol de la carte télécharge des tuiles de 6 Mo | `web/app.js:672-688` |
| 1.6 | Moyenne | Une tuile importée (ou le vidage du cache) n'atteint pas les workers déjà chargés | `web/app.js:746-768`, `web/backend.js:100-108` |
| 1.7 | Moyenne | `cacheInfo()` lit toutes les tuiles en mémoire au démarrage de la page | `web/tiles.js:398-408`, `web/app.js:769` |
| 1.8 | Moyenne (perf) | Le masque `needed` (~7 Mo) est recopié dans la mémoire wasm à chaque bloc de radiales | `web/worker.js:53`, `lib.rs:582` |
| 1.9 | Moyenne | L'export GeoTIFF relance tout le calcul (ou renvoie 503) alors que la grille est déjà en mémoire | `web/app.js:646-655`, `web/backend.js:193-221` |
| 2.x | Basse | Divers : robustesse, validations, messages, documentation | voir §2 |
| 3.x | — | Améliorations : performances, architecture, CI | voir §3 |

---

## 1. Bugs significatifs

### 1.1 Éviction des tuiles d'une couverture en cours (résultat faux, silencieux) — **Haute**

**Mécanisme**
- Chaque worker garde au plus `MAX_RESIDENT = 16` tuiles (`web/worker.js:13`). Au-delà, `useTiles` évince les plus anciennes, en protégeant seulement les tuiles de la requête en cours (`keep`, `worker.js:30-36`).
- Les requêtes interactives passent toutes par **le worker 0**, qui calcule aussi des radiales de la couverture :
  - l'altitude sous le curseur (`app.js:678-687`, déclenchée 300 ms après chaque mouvement de souris) ;
  - la liaison point à point (`backend.js:186-190`) ;
  - l'altitude d'un point (`backend.js:179-184`).
- Un worker traite ses messages entre deux blocs de radiales. Une requête d'altitude arrivée pendant une couverture est donc traitée au milieu du calcul. Son `useTiles([tuile survolée])` peut évincer des tuiles de la couverture.
- Les blocs suivants du worker 0 lisent alors `TileSet::elevation()`. Pour une tuile absente, cette fonction renvoie **0 m sans erreur** (§1.2).

**Scénario concret**
1. Couverture de 150 km vers 46° N, soit 24 tuiles. Plus de 16 tuiles dès environ 110 km de rayon.
2. Pendant le calcul, l'utilisateur déplace la souris au-dessus d'une autre case de 1°.
3. Le worker 0 charge la tuile survolée. `resident.size` passe à 25, et la boucle d'éviction retire les 9 tuiles les plus anciennes : ce sont des tuiles de la couverture, puisqu'elles ne sont pas dans `keep`.
4. Les radiales calculées ensuite par le worker 0 voient un terrain plat à 0 m. La carte contient des secteurs faux, et ce résultat est mis en cache (`covCache`).

Le cas fonctionne aussi sous 16 tuiles, avec une accumulation de survols, ou en lançant une liaison longue pendant la couverture.

**Seconde fenêtre de course**
- `Worker1.tiles()` demande d'abord `missing`, puis envoie `tiles` avec `have: true` pour les tuiles déclarées présentes (`backend.js:100-108`).
- Si une autre requête évince la tuile entre ces deux messages, `useTiles` l'ignore (`if (t.have) continue;`, `worker.js:26`). La tuile n'est alors jamais rechargée.

**Corrections proposées (à combiner)**
- **Épingler** les tuiles d'un calcul en cours : compteur de références incrémenté par `tiles`, décrémenté en fin de requête. On n'évince jamais une tuile épinglée.
- Dans `useTiles`, si une tuile marquée `have` n'est plus résidente, **renvoyer une erreur** pour que l'appelant renvoie les octets. Ne jamais l'ignorer.
- Réserver un **worker dédié** aux requêtes interactives (altitude, liaison), ou ne pas les envoyer au worker 0 pendant une couverture.
- Côté Rust, distinguer « tuile non chargée » et « mer » (§1.2) pour que ce type de bug produise une erreur, pas une carte fausse.

### 1.2 Tuile non chargée = 0 m silencieusement — Moyenne

`TileSet::elevation()` (`dem.rs:218-223`) et `nearest_global()` (`dem.rs:210-215`) renvoient `0.0` dans deux cas qui devraient être distincts :
- la tuile est connue comme mer (`Some(None)`) ;
- la tuile **n'est pas chargée du tout** (`None` du `HashMap`).

Le second cas révèle une erreur de programmation ou une course (§1.1). Il devrait remonter, au moins sous forme de compteur.

**Proposition**
- Renvoyer `NaN` pour une tuile absente.
- Compter ces points dans `coverage::radials` et `path_profile`, puis échouer avec une erreur 500 (« tile not loaded: N45E005 »), ou au minimum ajouter un compteur `missing_tile_samples` dans `stats`.

### 1.3 Un 403/404 est mis en cache comme « mer » pour toujours — Moyenne

`web/tiles.js:344-347` :

```js
if (r.status === 404 || r.status === 403) {
  await cache?.put(url, new Response('', { headers: { 'x-sea': '1' } }));
  return null;
}
```

- S3 renvoie 403 pour une clé absente quand le listage est interdit. Mais un 403 peut aussi venir d'une limitation de débit, d'une politique d'accès modifiée ou d'un proxy d'entreprise.
- Dans ce cas, une tuile terrestre est **enregistrée durablement comme mer**. Toutes les couvertures suivantes y voient un terrain plat à 0 m, sans aucun signal, jusqu'à ce que l'utilisateur vide le cache à la main.
- L'entrée « mer » n'a pas de date d'expiration.

**Proposition**
- Embarquer la **liste officielle des tuiles GLO-90 existantes**. 360 × 180 cases tiennent dans un bitmap d'environ 8 Ko, généré depuis la `tileList` Copernicus.
- Une tuile absente de la liste est de la mer, sans requête réseau. Une tuile présente dans la liste qui renvoie 403/404 est une **erreur**, et on ne la met pas en cache.
- À défaut, ajouter une date (`x-sea-date`) et une durée de validité courte aux entrées « mer ».

### 1.4 Tuiles d'une liaison prises sur l'emprise rectangulaire — Moyenne

`p2p_tiles` utilise `keys_checked(geo::path_bbox(a, b), LIMITS.max_tiles)` (`lib.rs:348-357`). C'est **toute l'emprise rectangulaire** du trajet, pas les cases qu'il traverse.

Mesure, liaison à 45° d'azimut depuis 45° N 0° E :

| Distance | Tuiles demandées (emprise) | Tuiles réellement traversées |
|---|---:|---:|
| 150 km | 6 | 3 |
| 300 km | 12 | 5 |
| 500 km | 30 | 9 |
| 1000 km | **84 → refusé** (`max_tiles = 64`) | 17 |

Conséquences :
- La limite annoncée `max_p2p_km = 1000` est inatteignable en diagonale.
- Une liaison de 500 km télécharge environ 180 Mo au lieu de 55 Mo.

**Proposition** : échantillonner le grand cercle (déjà fait dans `path_bbox`, tous les 10 km, ou au pas de la tuile), puis collecter les `TileKey` traversées.
- Les voisines immédiates sont nécessaires quand un point tombe à moins d'un pixel d'un bord, car l'interpolation bilinéaire va chercher la tuile voisine.
- Même remarque pour `elevation_tiles` avec plusieurs points dispersés : prendre les tuiles des points, pas l'emprise.

### 1.5 Le survol de la carte télécharge des tuiles — Moyenne

Le gestionnaire `mousemove` (`app.js:672-688`) appelle `/v1/elevation` 300 ms après chaque arrêt du curseur. Cette route **télécharge la tuile si elle n'est pas en cache** : environ 6 Mo, et jusqu'à 4 tuiles près d'un coin, à cause de la marge de ±0,01°.

Conséquences :
- En vue « France entière » (zoom 6), balayer la carte peut déclencher des dizaines de téléchargements, soit des centaines de Mo.
- Ces tuiles chargent la mémoire principale (`MEM_MAX = 32` tuiles, environ 190 Mo) et le worker 0.
- C'est aussi le déclencheur principal du §1.1.

**Proposition**
- Afficher l'altitude au survol **seulement si la tuile est déjà en cache** (ajouter une option `cacheOnly` à `getTiles`), ou au-delà d'un certain niveau de zoom (≥ 11, par exemple).
- Ne jamais lancer ce calcul sur un worker occupé par une couverture.

### 1.6 Tuile importée ou cache vidé : non propagé aux workers — Moyenne

- `importTile` (`tiles.js:391-395`) met à jour `mem` et le Cache API, mais **pas les workers**.
- `Worker1.tiles()` n'envoie les octets que pour les tuiles absentes du worker (`missing`). Si le worker possède déjà cette tuile, y compris comme mer (`null`, par exemple après le §1.3), la tuile importée est ignorée jusqu'au rechargement de la page.
- Corriger un faux « mer » en important le bon fichier n'a donc aucun effet visible.
- De même, `clearCache()` (`tiles.js:410-413`) ne vide pas les tuiles résidentes des workers.
- Le cache de résultats `covCache` (`backend.js:193`) n'est pas invalidé non plus : une couverture recalculée à l'identique renvoie l'ancien résultat.

**Proposition** : après un import ou un vidage, envoyer `unload_tile` à tous les workers pour les clés concernées (ou `resetPool()`), et vider `covCache`.

### 1.7 `cacheInfo()` lit toutes les tuiles au démarrage — Moyenne (perf)

- `cacheInfo` (`tiles.js:398-408`) fait `await r.clone().arrayBuffer()` sur **chaque** tuile en cache, seulement pour en connaître la taille.
- Elle est appelée au chargement de la page (`app.js:769`), après chaque import et après chaque vidage du cache.
- Avec 50 tuiles en cache, cela fait environ 300 Mo lus et alloués à chaque ouverture de l'application.

**Proposition**
- Enregistrer la taille dans un en-tête (`content-length` ou `x-size`) au moment du `cache.put`, puis lire seulement les en-têtes.
- Ou utiliser `navigator.storage.estimate()` pour une valeur globale.

### 1.8 Masque `needed` recopié à chaque bloc de radiales — Moyenne (perf)

- `worker.js:53` appelle `wasm.coverage_radials(m.body, needed, j0, j1)` avec le masque complet.
- Le paramètre `&[u8]` de wasm-bindgen est **copié dans la mémoire wasm à chaque appel** (allocation, copie, libération).
- Pour le cas du README (100 km, 6781 radiales × 1081 pas), le masque fait 7,3 Mo. Avec 8 workers, les blocs font 36 radiales, soit environ 189 appels : **≈ 1,4 Go recopiés** pour rien.
- La requête JSON est aussi re-désérialisée et re-validée à chaque bloc (`coverage_check` dans `coverage_radials`, `lib.rs:584`). C'est négligeable, mais évitable.

**Proposition** : une fonction `coverage_set_needed(mask)` qui stocke le masque et la spécification validée dans l'état du worker (`State`), appelée une fois par l'opération `needed`. `coverage_radials(j0, j1)` lit ensuite cet état. On peut aussi ne passer que la tranche `needed.subarray(j0*nk, j1*nk)`, en adaptant l'indexation côté Rust.

### 1.9 L'export GeoTIFF recalcule la couverture — Moyenne

- Le bouton GeoTIFF (`app.js:646-655`) renvoie la requête complète à `/v1/coverage` avec `format: 'geotiff'`.
- Cela ne marche sans recalcul que si le résultat est encore dans `covCache`, qui ne garde que les **4 derniers** résultats (`backend.js:194`).
- Au-delà :
  - le calcul complet est relancé (jusqu'à plusieurs dizaines de secondes), sans barre de progression ni bouton Annuler ;
  - si une autre couverture tourne, la réponse est une **erreur 503** (`backend.js:208`).
- La grille est pourtant déjà dans `ly.data`, et la géoréférence se déduit de `ly.bounds`, `width` et `height`.

**Proposition**
- Exporter directement via `grid_geotiff(width, height, west, north, dlon, dlat, ly.data)`, en gardant `dlon` et `dlat` dans `ly`.
- `covCache` peut alors disparaître ou être réduit. Aujourd'hui il duplique les données de `layers` : jusqu'à 4 × 144 Mo pour des grilles de 6001².

---

## 2. Bugs mineurs et points de robustesse

1. **Boucles orphelines après une erreur de worker** (`backend.js:256-267`)
   - Si un bloc échoue, `Promise.all` rejette, mais les autres boucles `while (next < n)` continuent d'envoyer des blocs.
   - `covBusy` repasse à `false` : une nouvelle couverture peut démarrer pendant que ces boucles tournent encore. Elles utilisent alors l'ancien `body` avec le nouveau masque `needed` (erreur « inconsistent polar point mask », ou travail inutile).
   - Correction : un drapeau `failed` partagé, testé dans la boucle, ou `resetPool()` en cas d'erreur.
2. **`GET /v1/elevation` sans paramètres** (`backend.js:284`) : `+null === 0`, donc une requête sans `lat`/`lon` renvoie l'altitude de (0, 0) au lieu d'une erreur 400.
3. **Code 503 absent de `STATUS_TEXT`** (`backend.js:148`) : `statusText` vide. Le message affiché vient du corps, donc l'impact est faible.
4. **Mode « quasi exact » présenté comme identique**
   - L'infobulle (`index.html:82`) promet « same result ».
   - `FastRadial::horizons` (`fast.rs:189-248`) cherche l'horizon sur l'enveloppe convexe construite pour une courbure de référence. Cette courbure peut s'écarter de la vraie jusqu'à `QC_REBUILD_TOL = 1e-3` en relatif.
   - Un point qui n'est pas sur cette enveloppe, mais qui serait l'horizon pour la courbure exacte, n'est pas atteignable par `refine`. L'écart reste de l'ordre de 0,6 m à 100 km : c'est une très bonne approximation, mais pas un résultat identique.
   - Les tests utilisent d'ailleurs des tolérances (`1e-9` sur θ, `1e-6` dB). Écrire « quasi identique » dans l'interface et la doc.
5. **Référence morte** : `fast.rs:28` renvoie à `docs/FAST_MODE.md`, absent du dépôt (le fichier n'a pas été repris de RustITM).
6. **Pas en longitude fixé à la latitude de l'émetteur** (`coverage.rs:128-153`) : une couverture qui traverse 50°, 60° ou 70° garde le pas de la latitude de l'émetteur. Au-delà de la frontière, la grille n'est plus « native GLO-90 ». À documenter au minimum.
7. **Nombre de radiales plafonné à 7200** (`coverage.rs:141-142`)
   - Sous 50° de latitude, au-delà d'environ 105 km de rayon, l'écart entre radiales au bord dépasse la taille d'un pixel (131 m à 150 km).
   - En mode `nearest`, plusieurs pixels voisins partagent alors un même point polaire : rendu en secteurs au bord.
   - L'estimation de l'interface en tient compte, la doc ne le dit pas.
8. **Profil affiché avec k = 4/3 fixe** (`app.js:351`), alors qu'ITM utilise un rayon effectif dérivé de N0 et de l'altitude moyenne du trajet. Le dégagement de Fresnel affiché diffère donc légèrement de la géométrie ITM. Possibilité : renvoyer `gamma_e` dans `intermediate` et l'utiliser.
9. **Message d'erreur peu lisible pour `fast`** : `FastOpt` est un enum `untagged` (`lib.rs:459-466`). `"fast": -1` ou `"fast": "yes"` produit « data did not match any variant of untagged enum FastOpt ». Un `deserialize_with` dédié donnerait le message prévu.
10. **Import de sites et de paramètres radio peu validé** (`app.js:241-250`)
    - Latitude et longitude ne sont pas bornées (un `lat: 200` est accepté puis échoue au calcul).
    - `j.radio` est fusionné tel quel dans l'état : des chaînes ou des valeurs hors plage persistent dans `localStorage`.
11. **Taille de canvas** (`app.js:513-517`) : une grille de 6001 × 6001 donne un canvas de 36 M pixels. Safari, et iOS surtout, limite la surface des canvas (environ 16 M pixels), et le rendu échoue sans message. Prévoir un rendu par tuiles ou un sous-échantillonnage d'affichage.
12. **Téléchargement tronqué** (`tiles.js:350`) : `new Uint8Array(buf, 0, 2)` lève une `RangeError` si le corps fait moins de 2 octets. Le message affiché est alors obscur. Tester `buf.byteLength` d'abord.
13. **`cache.put` sans `catch` pour les tuiles « mer »** (`tiles.js:345`) : un quota dépassé fait échouer toute la requête, alors que le cas « terre » est protégé (`tiles.js:354`).
14. **Mémoire sur mobile**
    - 8 workers par défaut, chacun avec jusqu'à 16 tuiles décodées (≈ 92 Mo) et sa propre mémoire wasm, qui ne rétrécit jamais.
    - S'y ajoutent 32 tuiles brutes côté page (≈ 190 Mo) et `covCache`.
    - Sur téléphone ou tablette, l'onglet peut être tué. Adapter `POOL_SIZE` et `MAX_RESIDENT` à `navigator.deviceMemory` quand il est disponible.
15. **Cache persistant non protégé** : sans `navigator.storage.persist()`, le navigateur peut évincer le cache de tuiles sous pression de stockage. Ce n'est pas un bug, mais un appel unique au démarrage améliore l'expérience.
16. **Cohérence de langue** : l'interface est passée en anglais, mais les commentaires, les descriptions des `Cargo.toml` et `build.sh` sont restés en français (« ITM erreur » dans `Display`, `lib.rs:159`). C'est purement cosmétique.

---

## 3. Améliorations proposées

### 3.1 Performances

- **Les workers lisent eux-mêmes le Cache API.**
  - Aujourd'hui, les tuiles transitent par le thread principal (`mem`, 190 Mo) puis sont clonées vers chaque worker : 8 workers × 24 tuiles × 6 Mo ≈ 1,1 Go copiés pour une couverture de 150 km.
  - Les workers ont accès à `caches` : chacun peut lire ses tuiles directement, et le thread principal ne fait que coordonner les téléchargements.
- **Décoder une seule fois.**
  - Chaque worker décompresse chaque tuile (Deflate + prédicteur). C'est l'essentiel des 0,5 à 1,5 s du « premier calcul » mesuré dans le README.
  - Décoder dans un worker puis diffuser le `Float32Array` décodé coûte une copie mémoire, beaucoup moins cher qu'un décodage.
- **Paralléliser `plan` et `assemble`.**
  - Le README note environ 0,4 s de phases série (plan, assemblage, copies). C'est ce qui limite le gain à 20 workers en mode rapide.
  - Le plan (un `distance` + `bearing` par pixel, 6,7 M pixels) se découpe facilement par bandes de lignes entre workers, et l'assemblage aussi.
- **Masque `needed` et requête gardés dans l'état du worker** (§1.8).
- **Profils de radiales** : `radial_profile` appelle `destination()` (une dizaine de fonctions trigonométriques) à chaque pas. On pourrait précalculer `sin`/`cos` de `delta` par pas, communs à toutes les radiales, mais cela casserait l'identité bit à bit avec RustITM. À ne faire que si cette contrainte est levée.

### 3.2 Architecture et robustesse

- **Gestion des tuiles par références** : épinglage pendant un calcul, et une erreur explicite plutôt qu'un 0 m (§1.1, §1.2).
- **Bitmap des tuiles terrestres** (§1.3) : il supprime les requêtes réseau vers les cases de mer et rend les 403/404 inattendus détectables.
- **Worker dédié aux requêtes interactives** : altitude et liaison restent réactives pendant une couverture, et cela supprime la contention sur le worker 0.
- **Annulation propre** : `resetPool()` en cas d'abandon fait perdre toutes les tuiles décodées de tous les workers, d'où le coût du premier calcul à nouveau. Un drapeau d'annulation testé entre deux blocs suffirait, puisque les blocs durent quelques dizaines de ms.

### 3.3 Tests et CI

- **CI sur les pull requests** : `.github/workflows/pages.yml` ne se déclenche que sur `push` vers `main`. Une PR (par exemple la mise à jour de dépendances #1) n'est testée qu'après sa fusion. Ajouter un workflow `pull_request` avec `cargo test`, `cargo clippy -- -D warnings`, `cargo fmt --check` et `./build.sh`.
- **`--locked`** sur `cargo test` et `cargo build` en CI, pour garantir l'utilisation de `Cargo.lock`.
- **Test de fumée JS** : `scripts/node_run.mjs` permet déjà d'exécuter le module wasm dans Node. Un petit jeu de tuiles synthétiques (ou une tuile réelle réduite) en CI vérifierait :
  - le contrat `coverage_tiles` → `coverage_plan` → `coverage_radials` → `coverage_finish` ;
  - l'identité bit à bit entre 1 et N workers.
- **Tests Rust absents**
  - `TileSet::elevation` aux bords de tuiles, y compris au changement de pas en longitude à 50°, et au voisinage de l'antiméridien.
  - `keys_for_bbox` et `path_bbox` à travers l'antiméridien.
  - Lecture GeoTIFF *PixelIsArea* et *PixelIsPoint* : seul l'aller-retour *PixelIsArea* est testé.

---

## 4. Ce qui est bien fait (à conserver)

- Fidélité à la référence NTIA, vérifiée bit à bit pour chaque optimisation (`delta_h_hinted_matches_reference_bit_for_bit`, `find_horizons_matches_reference_bit_for_bit`, `repeated_sub_matches_loop`).
- Découpage plan / radiales / assemblage, avec un test qui garantit l'identité entre le calcul par blocs et le calcul global (`chunked_radials_match_whole`).
- Allocation évitée dans les boucles chaudes : tableau sur la pile dans `compute_delta_h`, bandes de taille fixe dans `two_quantiles_hinted`.
- Échappement HTML systématique (`esc`) dans l'interface, et validation des couleurs importées.
- Chemins relatifs partout : le site fonctionne dans un sous-dossier.

---

## 5. Ordre de correction suggéré

1. §1.1 et §1.2 : seuls cas qui produisent un **résultat faux sans avertissement**.
2. §1.3 : même catégorie, mais déclenché par le réseau.
3. §1.5 et §1.7 : bande passante et mémoire consommées sans action de l'utilisateur.
4. §1.4, §1.6 et §1.9 : fonctionnalités incomplètes.
5. §1.8 et §3.1 : performances.
6. §3.3 : CI sur les PR, pour sécuriser la suite.

---

## 6. Corrections appliquées (12 décembre 2026)

### 6.1 Bugs significatifs (§1)

| # | Correction |
|---|---|
| 1.1 | **Épinglage des tuiles** par requête (`pin`/`unpin`) dans `web/worker.js` et `web/backend.js` : une couverture ne peut plus perdre ses tuiles à cause d'un survol ou d'une liaison. Une tuile annoncée `have` mais évincée est signalée (`stale`), puis rechargée par l'appelant au lieu d'être ignorée. Le survol est désactivé pendant une couverture. La limite de tuiles résidentes peut être dépassée temporairement tant que des tuiles sont épinglées. |
| 1.2 | `TileSet::elevation` et `nearest_global` renvoient `NaN` pour une tuile non chargée (la mer reste 0 m). Les échantillons manquants sont comptés (`take_missing`) : `p2p` et `elevation` échouent en 500 avec le nom de la tuile, et une couverture est refusée si `missing_tile_samples > 0`. Le compteur est exposé dans `x-coverage-stats`. |
| 1.3 | Liste officielle des tuiles GLO-90 embarquée dans `web/tile-list.js` (26 475 tuiles, bitmap 360 × 180, généré par `scripts/gen_tile_list.py`). Une case absente de la liste est la mer, sans requête réseau. Un 403/404 sur une tuile de la liste est une erreur et n'est plus mis en cache comme « mer ». Les anciennes entrées `x-sea` sont supprimées à la première lecture. |
| 1.4 | `p2p_tiles` suit le grand cercle (`geo::path_tiles`, échantillonnage à 500 m) et ajoute les voisines nécessaires à l'interpolation bilinéaire près des bords (`geo::add_point_tiles`). Une liaison diagonale de 1 000 km demande maintenant 19 tuiles au lieu de 84 (refusée avant). `elevation_tiles` utilise les tuiles des points, plus l'emprise rectangulaire. L'antiméridien est géré. |
| 1.5 | `GET /v1/elevation` ne lit que le cache (`cacheOnly`) : le survol ne télécharge plus de tuile. Il est aussi désactivé tant qu'une couverture tourne. |
| 1.6 | `invalidateTiles()` décharge les tuiles importées des workers et vide le pool après un vidage du cache. Une couverture en cours est annulée avant l'import/le vidage. `covCache` a été supprimé. |
| 1.7 | La taille des tuiles est stockée dans l'en-tête `x-size` lors du `cache.put` ; `cacheInfo()` ne lit plus que les en-têtes. Les anciennes entrées sans taille sont lues une fois puis réécrites avec `x-size`. |
| 1.8 | Le masque `needed` est mémorisé une fois par worker avec `coverage_set_needed()` ; `coverage_radials()` ne le reçoit plus à chaque bloc. |
| 1.9 | L'export GeoTIFF utilise la grille déjà en mémoire via `geotiff()`/`grid_geotiff`, sans repasser par `/v1/coverage` ni relancer le calcul. `covCache` (4 grilles) est supprimé. |

### 6.2 Bugs mineurs et robustesse (§2)

1. Boucles de radiales arrêtées par un drapeau `failed` partagé ; `resetPool()` est appelé en cas d'échec.
2. `GET /v1/elevation` valide la présence et la finitude de `lat`/`lon` (400 sinon), au lieu de renvoyer l'altitude de (0, 0).
3. `503` ajouté à `STATUS_TEXT`.
4. L'infobulle « Near-exact » ne promet plus un résultat identique ; `docs/FAST_MODE.md` précise l'écart (≈ 0,6 m à 100 km, tolérances de test).
5. `docs/FAST_MODE.md` ajouté (la référence morte de `fast.rs` est réparée).
6. Le pas en longitude fixé à la latitude de l'émetteur est documenté dans `coverage.rs` et le README.
7. Le plafond de 7 200 radiales et l'effet de secteur au bord sont documentés dans `coverage.rs` et le README.
8. `gamma_e` est renvoyé dans `intermediate` (`crates/itm/src/lib.rs`, `crates/itm-wasm/src/lib.rs`) et utilisé par le profil de terrain de l'interface à la place du `k = 4/3` fixe.
9. `FastOpt` a un `Deserialize` dédié : `fast: -1` ou `"yes"` produit maintenant « fast must be false, true or an integer between 0 and 100000 ». Tests ajoutés.
10. L'import de sites borne les coordonnées (±85°, ±180°), la hauteur (0,5–3000 m) et l'EIRP ; les paramètres radio sont assainis (plages, climat, polarisation, `mdvar`) à l'import comme au chargement du `localStorage`.
11. Le rendu canvas est plafonné à 16 M pixels et 4096 px de côté ; le GeoTIFF reste en pleine résolution.
12. Un téléchargement de moins de 2 octets est détecté avant la lecture du magic TIFF.
13. Plus de mise en cache des « mers » ; le `cache.put` des tuiles terrestres reste protégé par `catch`.
14. `POOL_SIZE`, `MAX_RESIDENT` et `MEM_MAX` sont adaptés à `navigator.deviceMemory` ; `covCache` ne consomme plus de mémoire.
15. `navigator.storage.persist()` est demandé au démarrage.
16. Les messages visibles (`ITM error`), les descriptions des `Cargo.toml` et les commentaires de `build.sh` sont passés en anglais. Les commentaires source restent majoritairement en français.

### 6.3 Tests et CI (§3.3)

- Nouveau workflow `.github/workflows/ci.yml` sur `pull_request`, `push` sur `main` et `workflow_dispatch` : `cargo fmt --all --check`, `cargo clippy --all-targets --locked -- -D warnings`, `cargo test --release --locked`, `node --check` sur les fichiers JS/MJS, puis `./build.sh`.
- `pages.yml` et `build.sh` utilisent `--locked`.
- Tests Rust ajoutés : bords de tuiles et voisines bilinéaires, tuile manquante = `NaN` + compteur, mer = 0 m, `keys_for_bbox`/`path_bbox`/`path_tiles` à l'antiméridien, lecture GeoTIFF *PixelIsPoint*, options `fast` valides et invalides.
- `scripts/node_run.mjs` mis à jour pour la nouvelle API (`coverage_set_needed`, `last_counts` à 3 valeurs, `coverage_finish` avec les échantillons manquants).

### 6.4 Non réalisé

- Les optimisations lourdes de §3.1 : lecture directe du Cache API par les workers, décodage unique de tuile, parallélisation de `plan` et `assemble`.
- Le worker dédié aux requêtes interactives : l'épinglage et les erreurs explicites garantissent déjà l'intégrité, sans coût mémoire supplémentaire.

### 6.5 Vérifications

- `cargo fmt --all --check` ✅
- `cargo clippy --all-targets --locked -- -D warnings` ✅
- `cargo test --release --locked` ✅ (29 tests ; 30 après §7)
- `./build.sh` ✅
- `node --check` sur `web/*.js` et `scripts/*.mjs` ✅
- Test navigateur Chromium : `p2p`, altitude, couverture, annulation puis relance, GeoTIFF, déchargement/rechargement de tuile ✅

### 6.6 Fichiers ajoutés

- `.github/workflows/ci.yml`
- `web/tile-list.js` (bitmap généré)
- `scripts/gen_tile_list.py` (générateur reproductible)
- `docs/FAST_MODE.md`

---

## 7. Vérification des corrections (12 décembre 2026)

Relecture du commit `880b39c` (§6). Les corrections de §1 à §3 sont en place et conformes à la description. Deux régressions introduites par ces corrections ont été trouvées et corrigées.

### 7.1 Régressions corrigées

| # | Gravité | Problème | Correction |
|---|---|---|---|
| R1 | **Haute** | **Une tuile terrestre pouvait être chargée comme mer (0 m), sans erreur.** `getTile` partageait la promesse en cours (`inflight`) entre une lecture `cacheOnly` (survol) et un chargement complet (liaison, couverture). Si le survol interrogeait le cache juste avant une liaison ou une couverture sur la même tuile absente du cache, le chargement complet recevait `undefined`. Le worker appelait alors `load_tile(lat, lon, undefined)`, c'est-à-dire « mer ». Le compteur de §1.2 ne voit rien, car la tuile est bien « chargée ». | `web/tiles.js` : un chargement complet ne réutilise jamais une lecture `cacheOnly` (clés `inflight` distinctes) ; une lecture `cacheOnly` peut, elle, attendre un téléchargement en cours. `web/backend.js` : `withTiles` refuse toute tuile `undefined` (404 en `cacheOnly`, 500 sinon) au lieu de la transmettre aux workers. |
| R2 | Moyenne | **Liaison refusée à tort (500 « tile not loaded »).** `geo::path_tiles` échantillonne le trajet tous les 500 m et n'ajoute une tuile voisine qu'à moins d'un pixel d'un bord. Un trajet qui coupe le coin d'une tuile entre deux échantillons ne la demande pas, alors que `path_profile` (pas d'environ 90 m) y lit des altitudes. Grâce au §1.2 l'erreur est explicite, mais la liaison échoue. | `geo::add_point_tiles_margin` : la tolérance aux bords vaut un pixel plus un demi-pas d'échantillonnage (250 m). Nouveau test `path_tiles_cover_every_profile_sample` : 400 trajets qui passent près d'un coin de tuile et 300 trajets aléatoires ; chaque échantillon du profil, voisines bilinéaires comprises, doit être couvert. Ce test échoue sans la correction. Le nombre de tuiles ne change pas (1000 km en diagonale : 19 tuiles). |

### 7.2 Points vérifiés sans problème

- Épinglage (`pin`/`unpin`) : libéré dans un `finally` pour l'altitude, la liaison et la couverture, y compris sur des workers déjà terminés.
- Arrêt des boucles de radiales (`failed`) et annulation : pas de bloc envoyé avec l'état d'une autre couverture.
- `coverage_set_needed` : le masque est renvoyé à chaque couverture, y compris vide en mode `bilinear`, donc jamais périmé.
- Export GeoTIFF direct : `ly.bounds`, `width` et `height` redonnent exactement `west`, `north`, `dlon` et `dlat` de la grille calculée.
- Liste des tuiles GLO-90 (`web/tile-list.js`) : contrôles ponctuels corrects (terre en France, Caucase, Australie, Népal, Antarctique ; mer en plein Atlantique, au-delà de 89° N).
- Emprise des tuiles de couverture (`circle_bbox`) : marge de 2 % + 0,01°, suffisante pour l'interpolation bilinéaire au bord.
- Rendu canvas sous-échantillonné : les valeurs affichées au clic et l'export lisent la grille pleine résolution.

### 7.3 Vérifications

- `cargo fmt --all --check` ✅
- `cargo clippy --all-targets --locked -- -D warnings` ✅
- `cargo test --release --locked` ✅ (30 tests)
- `./build.sh` ✅
- `node --check` sur `web/*.js` et `scripts/*.mjs` ✅

