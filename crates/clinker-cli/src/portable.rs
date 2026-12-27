//! Self-contained renderer-only HTML export. The full editor uses the local viewer.

pub fn html(plot_json: &str) -> String {
    const CLUSTERMAP: &str = include_str!("../assets/viewer/vendor/clustermap/clustermap.mjs");
    let safe_json = plot_json
        .replace('&', "\\u0026")
        .replace('<', "\\u003c")
        .replace('>', "\\u003e")
        .replace('\u{2028}', "\\u2028")
        .replace('\u{2029}', "\\u2029");
    let mut html = String::with_capacity(CLUSTERMAP.len() + safe_json.len() + 1_024);
    html.push_str(
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">\
         <meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\
         <title>clinker plot</title><style>html,body{width:100%;height:100%;margin:0;overflow:hidden;font-family:system-ui,sans-serif}\
         #plot{position:relative;width:100%;height:100%;overflow:hidden}svg.clusterMap{display:block}</style></head><body>\
         <div id=\"plot\"></div><script type=\"module\">",
    );
    html.push_str(CLUSTERMAP);
    html.push_str("\nconst data=");
    html.push_str(&safe_json);
    html.push_str(
        ";if(data.links && data.links.querySet){const x=data.links;for(const k of ['geneClusterRanks','setOffsets','setGenes','querySet','targetSet'])x[k]=Uint32Array.from(x[k]);for(const k of ['identity','similarity'])x[k]=Float32Array.from(x[k]);data.links=FactorisedMatches.fromTransferred(x);}clusterMap().mount(document.querySelector('#plot'),data);</script></body></html>",
    );
    html
}
