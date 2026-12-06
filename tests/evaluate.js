const fs=require('fs'),{solve}=require('../model.js');
const inputs=JSON.parse(fs.readFileSync(0,'utf8'));
const results=inputs.map(x=>solve(x));process.stdout.write(JSON.stringify(results));
