import fs from 'node:fs';
const source=['chem.js','reactions.js','search.js','layout.js','editor.js','app.js'].map(n=>fs.readFileSync(n,'utf8').replace(/^import[^\n]+\n/gm,'').replace(/^export\s+/gm,'')).join('\n\n');
const html=fs.readFileSync('template.html','utf8').replace('<link rel="stylesheet" href="style.css">','<style>\n'+fs.readFileSync('style.css','utf8')+'\n</style>').replace('<script type="module" src="src/app.js"></script>','<script>\n(()=>{\n'+source+'\n})();\n</script>');
fs.writeFileSync('index.html',html);
