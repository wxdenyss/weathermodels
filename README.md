# Northeast DGZ lift viewer

A zoomable HRRR and RRFS map that updates itself every hour on GitHub Pages.

## Setup (about 10 minutes, once)

1. On github.com, create a new **public** repository, for example `dgz-viewer`.
2. Choose **uploading an existing file** and drag in `site`, `refresh.py`, `updater.py` and `README.md`. Commit.
3. Choose **Add file > Create new file**. Name it exactly `.github/workflows/update.yml`, paste in the contents of the `update.yml` file you received, and commit.
4. Go to **Settings > Pages** and set **Source** to **GitHub Actions**.
5. Go to **Actions**, open **Update weather data and publish site**, and press **Run workflow**. The first run takes roughly 10 minutes because it builds all three model runs.

Your site is then at `https://YOUR-USERNAME.github.io/dgz-viewer/`.

## Good to know

- HRRR refreshes hourly. RRFS and the 48-hour HRRR refresh after each 00Z, 06Z, 12Z and 18Z run finishes.
- GitHub can start scheduled jobs late, and pauses them in a public repository after 60 days without activity. Turn it back on from the Actions tab.
- `site/index.html` needs the data beside it, so opening it by double-clicking will not work.

Data: NOAA HRRR and RRFS through NOAA Open Data Dissemination. Not an official forecast.
